// Cohesive mantle thermal evolution (475 lines): isotropic seeding, Couette toroidal transpolar
// bicubic advection, lid thermal blanketing, Chandrasekhar-Stokes modal growth and direct Stokes update.
#include "sphere/fn/SphereMantleInternal.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/MantleStokes.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SpectralBasis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace derivean::sim {
namespace {

// Exact half-space erfc thermal boundary-layer RMS temperature anomaly across the mantle shell
// (Turcotte & Schubert 2014, §4.15 & §6.19–6.21; Herzberg et al. 2007; Dalton et al. 2014):
//   integral_0^inf [erfc(sqrt(pi)/2 * u)]^2 du = 2*(2 - sqrt(2)) / pi,
// giving sigma_T = deltaT_BL * sqrt((2 - sqrt(2)) * delta_TBL / (2 * pi * D_mantle)) (~56.4 K at Earth).
double boundaryLayerRmsKelvin(double potentialKelvin, double surfaceKelvin) {
    const double deltaT = std::max(0.0, potentialKelvin - surfaceKelvin);
    if (!(deltaT > 0.0)) return 0.0;
    const double boundaryM = mantleBoundaryDepth(potentialKelvin, surfaceKelvin, 1.0);
    const double blShare = std::clamp(boundaryM / MantleShellDepthM, 0.0, 1.0);
    constexpr double ErfcVarianceCoeff = (2.0 - std::numbers::sqrt2) / (2.0 * std::numbers::pi);
    return deltaT * std::sqrt(ErfcVarianceCoeff * blShare);
}

Vec3 sampleCachedVelocityEcef(const SpectralBasis& b, std::span<const Vec3> velEcef,
                              Vec3 northPoleVel, Vec3 southPoleVel, Vec3 unitDir) {
    const Vec3 u = normalized(unitDir);
    const MantleInterpolation sample = mantleInterpolation(b, u);
    const auto [na, nb, nc, nd] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    Vec3 vel3 = (velEcef[size_t(na)] * (1.0 - x) + velEcef[size_t(nb)] * x) * (1.0 - y)
              + (velEcef[size_t(nc)] * (1.0 - x) + velEcef[size_t(nd)] * x) * y;
    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const bool north = u.z > 0.0;
        const double cosRing = b.cosLat[size_t(north ? 0 : b.nLat - 1)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0)
            vel3 = vel3 * (1.0 - poleWeight) + (north ? northPoleVel : southPoleVel) * poleWeight;
    }
    return vel3 - u * dot(vel3, u);
}

// Bermejo & Staniforth (1992) quasi-monotone transpolar bicubic Lagrange interpolation.
double interpolateMantleCubic(const SpectralBasis& b, double lat, double lon, std::span<const double> field) {
    const int nLat = b.nLat, nLon = b.nLon;
    double l = std::fmod(lon, 2.0 * std::numbers::pi);
    if (l < 0.0) l += 2.0 * std::numbers::pi;
    const double fi = l / (2.0 * std::numbers::pi) * double(nLon);
    const int i1 = int(std::floor(fi)) % nLon;
    const double t = fi - std::floor(fi);
    const std::array<int, 4> cols{(i1 + nLon - 1) % nLon, i1, (i1 + 1) % nLon, (i1 + 2) % nLon};
    const std::array<double, 4> uW{
        -t * (t - 1.0) * (t - 2.0) / 6.0,
        (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0,
        -(t + 1.0) * t * (t - 2.0) / 2.0,
        (t + 1.0) * t * (t - 1.0) / 6.0,
    };

    int j1 = -1;
    if (lat <= b.lat[size_t(nLat - 1)]) j1 = nLat - 1;
    else if (lat < b.lat[0]) {
        // b.lat is strictly descending: find largest j1 in [0, nLat-2] with b.lat[j1] > lat >= b.lat[j1+1].
        int lo = 0, hi = nLat - 2;
        while (lo < hi) {
            const int mid = (lo + hi + 1) >> 1;
            if (b.lat[size_t(mid)] > lat) lo = mid;
            else hi = mid - 1;
        }
        j1 = lo;
    }

    const int halfLon = nLon / 2;
    const auto rowInfo = [&](int r, double& yOut, int& colShiftOut) -> int {
        if (r < 0) {
            const int rr = -1 - r;
            yOut = std::numbers::pi - b.lat[size_t(rr)];
            colShiftOut = halfLon;
            return rr;
        }
        if (r >= nLat) {
            const int rr = 2 * nLat - 1 - r;
            yOut = -std::numbers::pi - b.lat[size_t(rr)];
            colShiftOut = halfLon;
            return rr;
        }
        yOut = b.lat[size_t(r)];
        colShiftOut = 0;
        return r;
    };

    std::array<double, 4> yRow{};
    std::array<int, 4> physRow{}, shiftRow{};
    for (int k = 0; k < 4; ++k)
        physRow[size_t(k)] = rowInfo(j1 - 1 + k, yRow[size_t(k)], shiftRow[size_t(k)]);

    std::array<double, 4> vW{};
    for (int k = 0; k < 4; ++k) {
        double num = 1.0, den = 1.0;
        for (int m = 0; m < 4; ++m) {
            if (m == k) continue;
            num *= lat - yRow[size_t(m)];
            den *= yRow[size_t(k)] - yRow[size_t(m)];
        }
        vW[size_t(k)] = den != 0.0 ? num / den : 0.0;
    }

    double cubic = 0.0;
    for (int k = 0; k < 4; ++k) {
        double rowVal = 0.0;
        const int base = physRow[size_t(k)] * nLon;
        const int sh = shiftRow[size_t(k)];
        for (int c = 0; c < 4; ++c)
            rowVal += uW[size_t(c)] * field[size_t(base + (cols[size_t(c)] + sh) % nLon)];
        cubic += vW[size_t(k)] * rowVal;
    }

    double min4 = 0.0, max4 = 0.0;
    bool first = true;
    for (int r = 1; r <= 2; ++r) {
        const int base = physRow[size_t(r)] * nLon;
        const int sh = shiftRow[size_t(r)];
        for (int c = 1; c <= 2; ++c) {
            const double val = field[size_t(base + (cols[size_t(c)] + sh) % nLon)];
            if (first) { min4 = max4 = val; first = false; }
            else { min4 = std::min(min4, val); max4 = std::max(max4, val); }
        }
    }
    return std::clamp(cubic, min4, max4);
}

void updateDeepTimeState(SphereMantle& m, double timeYears) {
    const double siderealSec = std::max(14400.0, deepTimeAt(timeYears).siderealDay);
    const double solarSec = std::max(14400.0, solarDay(siderealSec));
    m.dayHours = solarSec / 3600.0;
    m.omega = 2.0 * std::numbers::pi / siderealSec;
    m.radiogenicHeat = radiogenicHeatAt(timeYears);
}

void exchangeLidHeat(const SpectralBasis& basis, std::span<double> anomaly, MantleLidCooling cooling, double dtYears) {
    if (cooling.conductance.empty()) return;
    if (cooling.conductance.size() != anomaly.size()) throw std::invalid_argument("lid cooling must cover the mantle grid");
    const bool hasCrustalFlux = !cooling.crustalHeatFlux.empty();
    if (hasCrustalFlux && cooling.crustalHeatFlux.size() != anomaly.size())
        throw std::invalid_argument("crustal radiogenic flux must cover the mantle grid");

    constexpr double heatCapacity = MantleDensity * SilicateHeatCapacity * MantleBlanketingDepthM;
    const double scale = dtYears * JulianYear / heatCapacity;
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

bool limitMantleAnomalies(const SpectralBasis& basis, std::span<double> anomaly, double maxAnomalyK) {
    const double boundK = std::max(1.0, maxAnomalyK);
    bool clipped = false;
    for (double& value : anomaly) {
        const double limited = std::clamp(value, -boundK, boundK);
        clipped |= value != limited;
        value = limited;
    }
    if (!clipped) return false;

    double integral = 0.0, area = 0.0;
    for (size_t i = 0; i < anomaly.size(); ++i) {
        const double weight = basis.weight[i / size_t(basis.nLon)];
        integral += weight * anomaly[i];
        area += weight;
    }
    const double mean = integral / area;
    const double scale = boundK / (boundK + std::abs(mean));
    for (double& value : anomaly) value = scale * (value - mean);
    return true;
}

} // namespace

double radiogenicHeatAt(double timeYears) {
    const double beforeGyr = (PresentAge - std::max(0.0, timeYears)) * 1.0e-9;
    return 0.382 * exact::exp2(beforeGyr / 4.468)
         + 0.017 * exact::exp2(beforeGyr / 0.7038)
         + 0.405 * exact::exp2(beforeGyr / 14.05)
         + 0.196 * exact::exp2(beforeGyr / 1.248);
}

SphereMantle makeSphereMantle(uint64_t seed, int truncation) {
    SphereMantle m;
    m.basis = sharedSpectralBasis(truncation);
    const SpectralBasis& b = m.spectralBasis();
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    m.temp.assign(total, 0.0);
    updateDeepTimeState(m, 0.0);

    // Isotropic spherical-shell thermal seed peaked at the Chandrasekhar (1961) critical
    // convective harmonic degree l_c = pi * R_mid / (sqrt(2) * D_mantle) (~3.77) and scaled
    // to the Turcotte & Schubert (2014) erfc boundary-layer RMS (~56.4 K at reference Earth).
    constexpr double ReferenceSurfaceK = 288.0;
    constexpr double MidRadiusM = PlanetRadius - 0.5 * MantleShellDepthM;
    constexpr double CriticalDegree = std::numbers::pi * MidRadiusM / (std::numbers::sqrt2 * MantleShellDepthM);
    const double targetRmsK = boundaryLayerRmsKelvin(ReferenceMantleKelvin, ReferenceSurfaceK);
    const auto shapeAt = [](int l) {
        const double x = double(l) / CriticalDegree;
        const double s = 1.0 + x * x;
        return x / (s * std::sqrt(s));
    };
    double unitVariance = 0.0;
    for (int l = 1; l <= b.truncation; ++l) {
        const double s = shapeAt(l);
        unitVariance += double(2 * l + 1) * (s * s) / 3.0;
    }
    const double normScale = unitVariance > 0.0 ? targetRmsK / std::sqrt(unitVariance) : 0.0;

    std::vector<double> tRe(size_t(b.modes), 0.0), tIm(size_t(b.modes), 0.0);
    const uint64_t tSeed = stream(seed, 0x4d414e54); // "MANT"
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectralMode(b.truncation, l, mOrd);
            const double amp = normScale * shapeAt(l);
            const double modeAmp = mOrd > 0 ? (amp / std::numbers::sqrt2) : amp;
            tRe[size_t(k)] = ranged(hash(tSeed, uint64_t(k) * 2), -modeAmp, modeAmp);
            tIm[size_t(k)] = mOrd > 0 ? ranged(hash(tSeed, uint64_t(k) * 2 + 1), -modeAmp, modeAmp) : 0.0;
        }
    }
    toGrid(b, tRe, tIm, m.temp);
    limitMantleAnomalies(b, m.temp, 0.5 * (ReferenceMantleKelvin - ReferenceSurfaceK));
    zeroMantleFlow(m);
    return m;
}

void stepSphereMantle(SphereMantle& m, MantleLidCooling cooling, const std::vector<double>& slabCooling,
                      double timeYears, double dtYears,
                      std::span<const double> plateVelEast,
                      std::span<const double> plateVelNorth,
                      SpectralWorkspace* externalWs,
                      Workers* workers) {
    if (dtYears <= 0.0) return;
    const SpectralBasis& b = m.spectralBasis();
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);
    struct MantleStepScratch {
        SpectralWorkspace spectral;
        std::vector<double> torEast, torNorth, nextTemp, tRe, tIm;
        std::vector<Vec3> torEcef;
    };
    static thread_local MantleStepScratch tlsScratch;
    SpectralWorkspace* ws = externalWs ? externalWs : &tlsScratch.spectral;

    const bool hasPlateInput = plateVelEast.size() == total && plateVelNorth.size() == total
        && (std::any_of(plateVelEast.begin(), plateVelEast.end(), [](double v) { return v != 0.0; })
            || std::any_of(plateVelNorth.begin(), plateVelNorth.end(), [](double v) { return v != 0.0; }));
    auto& torEast = tlsScratch.torEast;
    auto& torNorth = tlsScratch.torNorth;
    auto& torEcef = tlsScratch.torEcef;
    Vec3 torNorthPole{}, torSouthPole{};
    bool hasToroidalPlate = false;
    if (hasPlateInput) {
        helmholtzToroidal(b, plateVelEast, plateVelNorth, torEast, torNorth, ws);
        hasToroidalPlate = std::any_of(torEast.begin(), torEast.end(), [](double v) { return v != 0.0; })
                        || std::any_of(torNorth.begin(), torNorth.end(), [](double v) { return v != 0.0; });
        if (hasToroidalPlate) {
            torEcef.resize(total);
            for (int j = 0; j < nLat; ++j) {
                const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
                for (int i = 0; i < nLon; ++i) {
                    const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                    const double sinP = b.sinLon[size_t(i)], cosP = b.cosLon[size_t(i)];
                    const Vec3 east{-sinP, cosP, 0.0};
                    const Vec3 north{-sinL * cosP, -sinL * sinP, cosL};
                    torEcef[idx] = east * torEast[idx] + north * torNorth[idx];
                }
            }
            const double invLon = 1.0 / double(nLon);
            const int southBase = (nLat - 1) * nLon;
            for (int i = 0; i < nLon; ++i) {
                torNorthPole = torNorthPole + torEcef[size_t(i)];
                torSouthPole = torSouthPole + torEcef[size_t(southBase + i)];
            }
            torNorthPole = torNorthPole * invLon;
            torSouthPole = torSouthPole * invLon;
        }
    }

    auto& nextTemp = tlsScratch.nextTemp;
    nextTemp.resize(total);
    constexpr double heatCapacity = MantleDensity * SilicateHeatCapacity * MantleBlanketingDepthM;
    const double slabScale = dtYears * JulianYear / heatCapacity;
    const auto advectRows = [&](int jBegin, int jEnd) {
        for (int j = jBegin; j < jEnd; ++j) {
            const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
            for (int i = 0; i < nLon; ++i) {
                const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                double theta = m.temp[idx];
                if (hasToroidalPlate) {
                    const double sinP = b.sinLon[size_t(i)], cosP = b.cosLon[size_t(i)];
                    const Vec3 pos{cosL * cosP, cosL * sinP, sinL};
                    const Vec3 vel0 = torEcef[idx] * 0.5;
                    const Vec3 midPos = normalized(pos - vel0 * (0.5 * dtYears / PlanetRadius));
                    const Vec3 velMid = sampleCachedVelocityEcef(b, torEcef, torNorthPole, torSouthPole, midPos) * 0.5;
                    const Vec3 dep = normalized(pos - velMid * (dtYears / PlanetRadius));
                    const double dLat = approx::asin(std::clamp(dep.z, -1.0, 1.0));
                    const double dLon = approx::atan2(dep.y, dep.x);
                    theta = interpolateMantleCubic(b, dLat, dLon, m.temp);
                }
                const double slab = idx < slabCooling.size() ? slabCooling[idx] : 0.0;
                nextTemp[idx] = theta - slab * slabScale;
            }
        }
    };
    if (workers && hasToroidalPlate && nLat >= 16) workers->parallelFor(nLat, advectRows, 4);
    else advectRows(0, nLat);
    exchangeLidHeat(b, nextTemp, cooling, dtYears);
    updateDeepTimeState(m, timeYears + dtYears);

    const double liquidWeight = 1.0 - mantleSolidFraction(cooling.potentialKelvin);
    const bool openMagma = !cooling.magmaOceanClosed && liquidWeight > 0.5;
    const double activeSpeed = (!cooling.magmaOceanClosed && !openMagma)
        ? std::max(m.rmsSpeed, mantleConvectionSpeed(cooling.potentialKelvin, cooling.surfaceKelvin))
        : m.rmsSpeed;
    const double overturns = dtYears * activeSpeed / MantleShellDepthM;
    const double stokesScale = computeMantleStokesScale(cooling.potentialKelvin, cooling.surfaceKelvin);
    if (cooling.magmaOceanClosed && overturns == 0.0 && !hasToroidalPlate && nextTemp == m.temp) {
        if (m.lastStokesScale > 0.0 && m.lastStokesScale != stokesScale)
            rescaleMantleStokesVelocity(m, cooling.potentialKelvin, cooling.surfaceKelvin);
        else if (m.lastStokesScale <= 0.0 && stokesScale > 0.0
                 && (!cooling.conductance.empty() || !slabCooling.empty() || m.rmsSpeed > 0.0))
            solveStokesVelocityField(m, stokesScale, ws);
        return;
    }

    auto& tRe = tlsScratch.tRe;
    auto& tIm = tlsScratch.tIm;
    toSpectral(b, nextTemp, tRe, tIm, ws);
    tRe[0] = tIm[0] = 0.0;

    std::array<double, 129> degreePower{};
    double totalPower = 0.0;
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        const double weight = mOrd == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectralMode(b.truncation, l, mOrd);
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
            const double uMagma = exact::cbrt(SilicateExpansion * Gravity * SilicateThermalDiffusivity * deltaT * nuMagma);
            if (uMagma > 0.0) {
                const double tauMagmaYears = (MantleShellDepthM / uMagma) / JulianYear;
                const double fluctRmsK = (SilicateThermalDiffusivity * deltaT * nuMagma) / (MantleShellDepthM * uMagma);
                if (rmsT > fluctRmsK && tauMagmaYears > 0.0) {
                    const double targetRms = fluctRmsK
                        + (rmsT - fluctRmsK) * exact::exp(-dtYears / tauMagmaYears);
                    const double relax = targetRms / rmsT;
                    for (size_t k = 1; k < tRe.size(); ++k) { tRe[k] *= relax; tIm[k] *= relax; }
                }
            }
        }
    } else if (overturns > 0.0) {
        // Chandrasekhar (1961) Ch. II Table III & Ch. VI / Bunge et al. (1996) / Turcotte & Schubert (2014)
        // §6.19–6.21: spherical-shell Rayleigh-Bénard modal stability with convective eddy diffusivity
        // kappa_eff = kappa * (1 + Pe) where Pe = u_conv * D / kappa.
        constexpr double ChandrasekharRigidRaC = 1707.762;
        constexpr double BulkRayleighCoeff = SilicateDensity * Gravity * SilicateExpansion
            * MantleShellDepthM * MantleShellDepthM * MantleShellDepthM / SilicateThermalDiffusivity;
        const double etaBulk = BulkMantleRefViscosity * std::max(1.0e-6, mantleSolidViscosityRatio(cooling.potentialKelvin));
        const double rayleigh = BulkRayleighCoeff * deltaT / etaBulk;
        const double uConvMps = mantleConvectionSpeed(cooling.potentialKelvin, cooling.surfaceKelvin) / JulianYear;
        const double peclet = uConvMps * MantleShellDepthM / SilicateThermalDiffusivity;
        const double supercriticality = (rayleigh / (1.0 + peclet)) / ChandrasekharRigidRaC;
        // Fundamental vertical mode k_z = pi / D_mantle with half-wavelength mixing length
        // l_mix = 1 / (2 * k_z) = D_mantle / (2 * pi): convective eddy decay rate per overturn is
        // (kappa + u_conv / (2 * k_z)) * k_z^2 * (D_mantle / u_conv) = (pi / 2) * (1 + 2 * pi / Pe).
        const double diffPerOverturn = peclet > 0.0
            ? (0.5 * std::numbers::pi) * (1.0 + (2.0 * std::numbers::pi) / peclet)
            : (0.5 * std::numbers::pi);

        const auto modalWork = mantleStokesModalWork();
        constexpr double MidRadiusM = PlanetRadius - 0.5 * MantleShellDepthM;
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
                const double expNeg2 = exact::exp(-2.0 * r * overturns);
                const double ratio = degreePower[size_t(l)] / eSat;
                const double denom = expNeg2 + ratio * (1.0 - expNeg2);
                gainByL[size_t(l)] = 1.0 / std::sqrt(std::max(1.0e-30, denom));
            } else {
                gainByL[size_t(l)] = exact::exp(r * overturns);
            }
        }
        for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
            for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
                const int k = spectralMode(b.truncation, l, mOrd);
                const double gain = gainByL[size_t(l)];
                tRe[size_t(k)] *= gain;
                tIm[size_t(k)] *= gain;
            }
        }
    }

    toGrid(b, tRe, tIm, m.temp, ws);
    const bool clipped = limitMantleAnomalies(b, m.temp, 0.5 * std::max(1.0, deltaT));
    // Avoid redundant forward SHT whenever temperature stayed within symmetric TBL contrast.
    if (clipped) solveStokesVelocityField(m, stokesScale, ws);
    else solveStokesFromSpectral(m, tRe, tIm, stokesScale, ws);
}

} // namespace derivean::sim
