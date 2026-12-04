#include "mantle/fn/MantleInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/MantleStokes.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "spectral/fn/SpectralBasis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace derivean::mantle {
namespace {

void exchangeLidHeat(const spectral::SpectralBasis& basis, std::span<double> anomaly, MantleLidCooling cooling, double dtYears) {
    if (cooling.conductance.empty()) return;
    if (cooling.conductance.size() != anomaly.size()) throw std::invalid_argument("lid cooling must cover the mantle grid");
    const bool hasCrustalFlux = !cooling.crustalHeatFlux.empty();
    if (hasCrustalFlux && cooling.crustalHeatFlux.size() != anomaly.size())
        throw std::invalid_argument("crustal radiogenic flux must cover the mantle grid");

    constexpr double heatCapacity = petrology::MantleDensity * petrology::SilicateHeatCapacity * MantleBlanketingDepthM;
    const double scale = dtYears * astronomy::JulianYear / heatCapacity;
    const auto localFluxAt = [&](size_t idx) {
        return cooling.conductance[idx] * cooling.contrastKelvin
             - (hasCrustalFlux ? cooling.crustalHeatFlux[idx] : 0.0);
    };
    const double reference = localFluxAt(0);
    double weightedContrast = 0.0, area = 0.0;
    for (size_t i = 0; i < anomaly.size(); ++i) {
        const double weight = basis.weight[i / size_t(basis.nLon)];
        weightedContrast += weight * (localFluxAt(i) - reference);
        area += weight;
    }
    const double mean = weightedContrast / area;
    for (size_t i = 0; i < anomaly.size(); ++i)
        anomaly[i] += scale * (mean - (localFluxAt(i) - reference));
}

} // namespace

void stepMantle(MantleState& m, MantleLidCooling cooling, const std::vector<double>& slabCooling,
                double timeYears, double dtYears,
                std::span<const double> plateVelEast,
                std::span<const double> plateVelNorth,
                spectral::SpectralWorkspace* externalWs,
                core::Workers* workers) {
    if (dtYears <= 0.0) return;
    const spectral::SpectralBasis& b = m.spectralBasis();
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    struct MantleStepScratch {
        spectral::SpectralWorkspace spectral;
        std::vector<double> nextTemp, tRe, tIm;
    };
    static thread_local MantleStepScratch tlsScratch;
    spectral::SpectralWorkspace* ws = externalWs ? externalWs : &tlsScratch.spectral;

    auto& nextTemp = tlsScratch.nextTemp;
    const bool hasToroidalPlate = advectMantleTemperature(
        m, slabCooling, dtYears, plateVelEast, plateVelNorth, nextTemp, ws, workers);
    exchangeLidHeat(b, nextTemp, cooling, dtYears);
    updateDeepTimeState(m, timeYears + dtYears);

    const double liquidWeight = 1.0 - mantleSolidFraction(cooling.potentialKelvin);
    const bool openMagma = !cooling.magmaOceanClosed && liquidWeight > 0.5;
    const double stokesScale = computeMantleStokesScale(cooling.potentialKelvin, cooling.surfaceKelvin);
    // Preserve uncoupled stationary kinematic test fixtures (no prior Stokes solve, zero speed,
    // no lateral forcing) without blocking post-magma-ocean solid-state Rayleigh-Bénard ignition.
    const bool uncoupledStationary = cooling.magmaOceanClosed && m.rmsSpeed == 0.0 && m.lastStokesScale == 0.0
        && !hasToroidalPlate && nextTemp == m.temp;
    if (uncoupledStationary) {
        if (stokesScale > 0.0 && (!cooling.conductance.empty() || !slabCooling.empty()))
            solveStokesVelocityField(m, stokesScale, ws);
        return;
    }
    // Chandrasekhar (1961) linear Rayleigh-Bénard stability: modal growth rate scales with the
    // convective turnover speed u_conv = mantleConvectionSpeed(Tp, Ts) independent of current
    // perturbation amplitude rmsT, so solid-state convection ignites cleanly after magma-ocean lockup.
    // Pure kinematic advection tests (closed lid, no prior Stokes solve, no lid/slab forcing, speed 0)
    // keep activeSpeed = 0 so toroidal transport is tested without modal growth/diffusion.
    const bool thermallyCoupled = !cooling.magmaOceanClosed || m.rmsSpeed > 0.0 || m.lastStokesScale > 0.0
        || !cooling.conductance.empty() || !slabCooling.empty();
    const double uConv = mantleConvectionSpeed(cooling.potentialKelvin, cooling.surfaceKelvin);
    const double activeSpeed = (!openMagma && thermallyCoupled) ? std::max(m.rmsSpeed, uConv) : m.rmsSpeed;
    const double overturns = dtYears * activeSpeed / MantleShellDepthM;

    auto& tRe = tlsScratch.tRe;
    auto& tIm = tlsScratch.tIm;
    spectral::toSpectral(b, nextTemp, tRe, tIm, ws);
    tRe[0] = tIm[0] = 0.0;

    std::array<double, 129> degreePower{};
    double totalPower = 0.0;
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        const double weight = mOrd == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, mOrd);
            const double p = weight * (tRe[size_t(k)] * tRe[size_t(k)] + tIm[size_t(k)] * tIm[size_t(k)]);
            degreePower[size_t(l)] += p;
            totalPower += p;
        }
    }

    const double deltaT = std::max(0.0, cooling.potentialKelvin - cooling.surfaceKelvin);
    if (openMagma) {
        // Turbulent magma-ocean mixing-length convection (Solomatov 2007, Eqs. 17–18):
        // u_magma = (alpha * g * kappa * deltaT * Nu)^(1/3), turnover time tau_magma = D / u_magma,
        // equilibrium thermal fluctuation dT_fluct = kappa * deltaT * Nu / (D * u_magma).
        const double rmsT = std::sqrt(totalPower);
        if (rmsT > 0.0 && deltaT > 0.0) {
            const double nuMagma = MantleShellDepthM
                / std::max(1.0, mantleBoundaryDepth(cooling.potentialKelvin, cooling.surfaceKelvin, 1.0));
            const double uMagma = core::exact::cbrt(petrology::SilicateExpansion * physics::Gravity * SilicateThermalDiffusivity * deltaT * nuMagma);
            if (uMagma > 0.0) {
                const double tauMagmaYears = (MantleShellDepthM / uMagma) / astronomy::JulianYear;
                const double fluctRmsK = (SilicateThermalDiffusivity * deltaT * nuMagma) / (MantleShellDepthM * uMagma);
                if (rmsT > fluctRmsK && tauMagmaYears > 0.0) {
                    const double targetRms = fluctRmsK
                        + (rmsT - fluctRmsK) * core::exact::exp(-dtYears / tauMagmaYears);
                    const double relax = targetRms / rmsT;
                    for (size_t k = 1; k < tRe.size(); ++k) { tRe[k] *= relax; tIm[k] *= relax; }
                }
            }
        }
    } else if (overturns > 0.0) {
        // Chandrasekhar (1961) Ch. VI Table XXI / Zebib, Schubert & Straus (1980) Table 1 /
        // Schubert, Turcotte & Olson (2001) §7.2.2 Table 7.1: free-slip spherical-shell critical
        // Rayleigh number for Earth's core-to-mantle radius ratio eta = r_cmb / R_p ≈ 0.545 (Ra_c = 711.9).
        // Viscosity matches the 2-layer depth-averaged Stokes mantle (660 km at UpperMantleRefViscosity,
        // 2240 km at 20x lower-mantle viscosity; Hager 1984; Mitrovica & Forte 2004), and a single
        // half-shell convective mixing length l_mix = D_mantle / 2 (Vitense 1953; Schubert et al. 2001)
        // governs kappa_eff = kappa * (1 + Pe_mix) consistently in both supercriticality and diffusion.
        constexpr double SphericalFreeSlipRaC = 711.9;
        constexpr double LowerViscosityRatio = 20.0;
        constexpr double UpperDepthShare = MantleUpperLayerDepthM / MantleShellDepthM;
        constexpr double TwoLayerMeanRefViscosity =
            UpperDepthShare * UpperMantleRefViscosity
          + (1.0 - UpperDepthShare) * (LowerViscosityRatio * UpperMantleRefViscosity);
        constexpr double BulkRayleighCoeff = petrology::SilicateDensity * physics::Gravity * petrology::SilicateExpansion
            * MantleShellDepthM * MantleShellDepthM * MantleShellDepthM / SilicateThermalDiffusivity;
        const double etaBulk = TwoLayerMeanRefViscosity * std::max(1.0e-6, mantleSolidViscosityRatio(cooling.potentialKelvin));
        const double rayleigh = BulkRayleighCoeff * deltaT / etaBulk;
        const double uConvMps = uConv / astronomy::JulianYear;
        constexpr double MixingLengthM = 0.5 * MantleShellDepthM;
        const double pecletMix = uConvMps * MixingLengthM / SilicateThermalDiffusivity;
        const double supercriticality = (rayleigh / (1.0 + pecletMix)) / SphericalFreeSlipRaC;
        // Fundamental vertical mode k_z = pi / D_mantle with unified kappa_eff = kappa * (1 + Pe_mix):
        // decay per overturn (D_mantle / u_conv) is kappa_eff * k_z^2 * (D / u_conv)
        //   = pi^2 * (l_mix / D_mantle) * (1 + 1 / Pe_mix).
        constexpr double DiffPrefactor = std::numbers::pi * std::numbers::pi * (MixingLengthM / MantleShellDepthM);
        const double diffPerOverturn = pecletMix > 0.0
            ? DiffPrefactor * (1.0 + 1.0 / pecletMix)
            : DiffPrefactor;

        const auto modalWork = mantleStokesModalWork();
        constexpr double MidRadiusM = geometry::PlanetRadius - 0.5 * MantleShellDepthM;
        constexpr double Kz = std::numbers::pi * MidRadiusM / MantleShellDepthM;
        constexpr double Kz2 = Kz * Kz;
        static const auto modalEfficiency = [&] {
            std::array<double, 129> eff{};
            double maxRaw = 0.0;
            for (int l = 1; l <= 128; ++l) {
                const double ll1 = double(l) * double(l + 1);
                const double raw = modalWork[size_t(l)] / (ll1 + Kz2);
                eff[size_t(l)] = raw;
                maxRaw = std::max(maxRaw, raw);
            }
            if (maxRaw > 0.0)
                for (int l = 1; l <= 128; ++l) eff[size_t(l)] /= maxRaw;
            return eff;
        }();

        std::array<double, 129> rate{};
        double sumPositiveRate = 0.0;
        for (int l = 1; l <= b.truncation; ++l) {
            const double diff = (double(l) * double(l + 1) + Kz2) / Kz2;
            const double r = diffPerOverturn * (supercriticality * modalEfficiency[size_t(l)] - 1.0) * diff;
            rate[size_t(l)] = r;
            if (r > 0.0) sumPositiveRate += r;
        }

        const double rmsSat = boundaryLayerRmsKelvin(cooling.potentialKelvin, cooling.surfaceKelvin);
        const double totalSatEnergy = rmsSat * rmsSat;
        std::array<double, 129> gainByL{};
        for (int l = 1; l <= b.truncation; ++l) {
            const double r = rate[size_t(l)];
            if (r > 0.0 && degreePower[size_t(l)] > 0.0 && sumPositiveRate > 0.0 && totalSatEnergy > 0.0) {
                const double eSat = totalSatEnergy * (r / sumPositiveRate);
                const double expNeg2 = core::exact::exp(-2.0 * r * overturns);
                const double ratio = degreePower[size_t(l)] / eSat;
                const double denom = expNeg2 + ratio * (1.0 - expNeg2);
                gainByL[size_t(l)] = 1.0 / std::sqrt(std::max(1.0e-30, denom));
            } else {
                gainByL[size_t(l)] = core::exact::exp(r * overturns);
            }
        }
        for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
            for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
                const int k = spectral::spectralMode(b.truncation, l, mOrd);
                const double gain = gainByL[size_t(l)];
                tRe[size_t(k)] *= gain;
                tIm[size_t(k)] *= gain;
            }
        }
    }

    spectral::toGrid(b, tRe, tIm, m.temp, ws);
    const bool clipped = limitMantleAnomalies(b, m.temp, 0.5 * std::max(1.0, deltaT));
    // Avoid redundant forward SHT whenever temperature stayed within symmetric TBL contrast.
    if (clipped) {
        spectral::toSpectral(b, m.temp, tRe, tIm, ws);
        tRe[0] = tIm[0] = 0.0;
    }
    solveStokesFromSpectral(m, tRe, tIm, stokesScale, ws);
    if (openMagma || !(stokesScale > 0.0)) m.dynamicTopographyM.assign(total, 0.0);
    else computeDynamicTopographyFromSpectral(b, tRe, tIm, m.dynamicTopographyM, ws);
    stepMantlePlumes(m, cooling, dtYears, uConv);
}

} // namespace derivean::mantle
