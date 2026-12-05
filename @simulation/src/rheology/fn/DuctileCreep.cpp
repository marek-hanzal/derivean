// Unified 2 K L1 lookup for Hirth & Kohlstedt (2003) dry/wet olivine dislocation (n = 3.5) &
// diffusion (n = 1) creep, Gleason & Tullis (1995) wet quartzite creep (n = 4.0), Mei et al. (2010)
// Peierls plasticity, and shared-stress composite Newton-Raphson viscosity solving.
#include "petrology/constant/Silicate.hpp"
#include "rheology/fn/LidStrengthInternal.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::rheology {
namespace {

// Axial-to-second-invariant viscosity prefactor at ReferenceStrain (Ranalli 1995 Eq. 4.24;
// Gerya 2010 Eq. 6.13): eta = (1/2) * (2 / (3^((n+1)/2) * A_Pa))^(1/n) * eps_ref^(1/n - 1).
double dislocationPrefactorPaS(double aMpa, double n, double fugacityFactor = 1.0) {
    const double aPa = aMpa * core::exact::pow(1.0e-6, n) * fugacityFactor;
    const double tensorFactor = 2.0 / (core::exact::pow(3.0, 0.5 * (n + 1.0)) * aPa);
    return 0.5 * core::exact::pow(tensorFactor, 1.0 / n) * core::exact::pow(ReferenceStrain, 1.0 / n - 1.0);
}

double computePeierlsYieldPa(double kelvin) {
    // Convert axial Mei et al. (2010) Eq. (3) Peierls yield stress to second-invariant shear stress
    // tau_II = sigma / sqrt(3) at axial equivalent strain rate eps_ax = (2 / sqrt(3)) * eps_II
    // (Ranalli 1995; Gerya 2010), matching dislocationPrefactorPaS and byerleeThrustShearStressPa.
    constexpr double InvSqrt3 = 0.57735026918962576451;
    return peierlsUniaxialYieldPa(kelvin, (2.0 * InvSqrt3) * ReferenceStrain) * InvSqrt3;
}

} // namespace

double peierlsUniaxialYieldPa(double kelvin, double strainRatePerSec) {
    // Mei et al. (2010, JGR 115, B08204, Eq. 3; DOI 10.1029/2009JB006873):
    //   eps_P = A_P * sigma_MPa^2 * exp[-(E_P / (R * T)) * (1 - sqrt(sigma / sigma_P))]
    // with A_P = 1.4e-7 s^-1 MPa^-2, E_P = 320 kJ/mol, sigma_P = 5.9 GPa (p = 1/2, q = 1).
    // In terms of u = sqrt(sigma / sigma_P) in (0, 1):
    //   g(u) = 4 ln(u) - alpha * (1 - u) + ln(A_P * sigma_P_MPa^2 / eps) = 0, g'(u) = 4/u + alpha > 0.
    constexpr double SigmaPMpa = 5900.0;
    constexpr double SigmaPPa = 5.9e9;
    constexpr double AP = 1.4e-7; // s^-1 MPa^-2
    constexpr double EpOverR = 320'000.0 / physics::MolarGasConstant;
    const double eps = std::max(1.0e-30, strainRatePerSec);
    const double logRateRatio = core::exact::log((AP * SigmaPMpa * SigmaPMpa) / eps);
    const double alpha = EpOverR / std::max(150.0, kelvin);
    double u = alpha > logRateRatio
        ? std::clamp(1.0 - logRateRatio / alpha, 0.05, 0.99)
        : std::clamp(core::exact::exp(0.25 * (alpha - logRateRatio)), 1.0e-6, 0.25);
    for (int it = 0; it < 20; ++it) {
        const double g = 4.0 * core::exact::log(u) - alpha * (1.0 - u) + logRateRatio;
        const double dg = 4.0 / u + alpha;
        const double next = std::clamp(u - g / dg, 1.0e-12, 0.999999999);
        if (std::abs(next - u) <= 1.0e-12 * u) { u = next; break; }
        u = next;
    }
    return SigmaPPa * u * u;
}

double logGrainSpan() {
    static const double value = core::exact::log(IntactGrainDiamM / MyloniteGrainDiamM);
    return value;
}

// Single 851-entry 2 K lookup table (~40.8 KB) storing zero-pressure Hirth & Kohlstedt (2003)
// Table 1 dry/wet olivine dislocation and diffusion creep, Gleason & Tullis (1995) wet quartzite
// dislocation creep, and Mei et al. (2010) / Evans & Goetze (1979) Peierls yield stress.
TempStrengthRow tempStrengthAt(double kelvin) {
    constexpr int ColdK = 200, HotK = 1900, StepK = 2;
    constexpr size_t Count = size_t((HotK - ColdK) / StepK + 1);
    static const auto table = [] {
        const double dryDislPref = dislocationPrefactorPaS(1.1e5, StressExponent);
        const double wetDislPref = dislocationPrefactorPaS(90.0, StressExponent, core::exact::pow(1000.0, 1.2));
        const double quartzPref = dislocationPrefactorPaS(1.1e-4, QuartzStressExponent);
        // Diffusion creep (n = 1, p = 3): axial-to-tensor conversion eta = d^3 / (3 A_Pa) * exp(H / R T).
        constexpr double D0CubeUm3 = IntactGrainDiamUm * IntactGrainDiamUm * IntactGrainDiamUm;
        constexpr double DryDiffPref = D0CubeUm3 / (3.0 * 1.5e9 * 1.0e-6);
        constexpr double WetDiffPref = D0CubeUm3 / (3.0 * 1.0e6 * 1.0e-6 * 1000.0);
        constexpr double DryDislActK = 530'000.0 / (StressExponent * physics::MolarGasConstant);
        constexpr double WetDislActK = 480'000.0 / (StressExponent * physics::MolarGasConstant);
        constexpr double DryDiffActK = 375'000.0 / physics::MolarGasConstant;
        constexpr double WetDiffActK = 335'000.0 / physics::MolarGasConstant;
        constexpr double QuartzActK = 223'000.0 / (QuartzStressExponent * physics::MolarGasConstant);
        const double logMaxEta = core::exact::log(MaxProfileEta);
        std::array<TempStrengthRow, Count> result{};
        for (size_t i = 0; i < Count; ++i) {
            const double t = ColdK + double(i) * StepK;
            const double tFloor = std::max(250.0, t);
            result[i] = {
                std::min(logMaxEta, core::exact::log(dryDislPref) + DryDislActK / t),
                std::min(logMaxEta, core::exact::log(wetDislPref) + WetDislActK / t),
                std::min(logMaxEta, core::exact::log(DryDiffPref) + DryDiffActK / tFloor),
                std::min(logMaxEta, core::exact::log(WetDiffPref) + WetDiffActK / tFloor),
                std::min(logMaxEta, core::exact::log(quartzPref) + QuartzActK / tFloor),
                computePeierlsYieldPa(t),
            };
        }
        return result;
    }();
    const double bin = (std::clamp(kelvin, double(ColdK), double(HotK)) - ColdK) / StepK;
    const size_t i = std::min(size_t(bin), Count - 2);
    const double f = bin - double(i);
    const auto& lo = table[i];
    const auto& hi = table[i + 1];
    // Geometric (log-linear) interpolation matches Arrhenius exp(Q/RT) to < 0.01% across 2 K bins.
    return {core::exact::exp(flerp(lo.dryDislEta0, hi.dryDislEta0, f)),
            core::exact::exp(flerp(lo.wetDislEta0, hi.wetDislEta0, f)),
            core::exact::exp(flerp(lo.dryDiffEta0, hi.dryDiffEta0, f)),
            core::exact::exp(flerp(lo.wetDiffEta0, hi.wetDiffEta0, f)),
            core::exact::exp(flerp(lo.quartzEta, hi.quartzEta, f)),
            flerp(lo.peierlsYield, hi.peierlsYield, f)};
}

double strainFactor(double rate) {
    constexpr int Octaves = 24;
    constexpr int Intervals = 32;
    constexpr double tableRange = double(1u << Octaves);
    const double reduced = std::max(1.0, rate / MinimumStrain);
    if (reduced >= tableRange) return core::exact::pow(rate / ReferenceStrain, StrainExponent);
    struct Table {
        std::array<double, Octaves> exponent;
        std::array<double, Intervals + 1> mantissa;
    };
    static const Table table = [] {
        Table result;
        for (int i = 0; i < Octaves; ++i)
            result.exponent[i] = core::exact::pow(std::ldexp(MinimumStrain / ReferenceStrain, i), StrainExponent);
        for (int i = 0; i <= Intervals; ++i)
            result.mantissa[i] = core::exact::pow(1.0 + double(i) / Intervals, StrainExponent);
        return result;
    }();
    const uint64_t bits = std::bit_cast<uint64_t>(reduced);
    const int exponent = int((bits >> 52) & 0x7FFu) - 1023;
    const double mantissa = double(bits & 0x000FFFFFFFFFFFFFULL) * (1.0 / double(1ULL << 52));
    const double position = mantissa * Intervals;
    const int interval = std::min(int(position), Intervals - 1);
    return table.exponent[exponent] * flerp(table.mantissa[interval], table.mantissa[interval + 1], position - interval);
}

// Smooth C^infty p=8 power-mean minimum (a^-8 + b^-8)^(-1/8) using only multiplications and
// IEEE-754 exact std::sqrt. Regularizes sharp Bingham rigid-cap/yield knees (Spiegelman et al. 2016;
// Rudi et al. 2020) smoothly across the transition while staying exact once a/b >= 8 (r^8 <= 6e-8).
double smoothMinP8(double a, double b) noexcept {
    if (!(a > 0.0) || !(b > 0.0)) return 0.0;
    const double lo = std::min(a, b);
    const double hi = std::max(a, b);
    const double r = lo / hi;
    if (r <= 0.125) return lo;
    const double r2 = r * r;
    const double r4 = r2 * r2;
    const double r8 = r4 * r4;
    return lo / std::sqrt(std::sqrt(std::sqrt(1.0 + r8)));
}

// Physical asthenospheric Perzyna viscous background (Spiegelman et al. 2016 §2.2):
// guarantees strictly positive tangent hardening d(tau)/d(eps) >= 2 * PerzynaBackgroundEta > 0
// at extreme rift strain rates (< 0.15% of FaultZoneCapPaS at ReferenceStrain).
constexpr double PerzynaBackgroundEta = 1.0e19;

// Solves the exact strictly-increasing, strictly-convex shared-stress composite creep equation
//   f(sigma) = eps_diff(sigma) + eps_disl(sigma) + eps_quartz(sigma) - rate = 0
// on (0, 2.5*sigmaLimit) via safeguarded Newton-Raphson (typically 2-5 iterations to < 1e-12 residual)
// and blends ductile, rigid-cap, and plastic-yield branches smoothly across the Bingham knee.
double solveCappedDuctileViscosity(double rate, double inverseRate, double cap, double yield,
                                   double etaDiff, double etaDislRef, double etaQuartzRef,
                                   double dislStrainFactor, double quartzRoot4) {
    const double sigmaCap = 2.0 * cap * rate;
    const double sigmaLimit = std::min(yield, sigmaCap);
    if (!(sigmaLimit > 0.0)) return 0.0;

    // Smooth-knee fast-path: when ductile creep at 2.5*sigmaLimit produces strain rate <= rate,
    // sigma_ductile >= 2.5*sigmaLimit (r^8 <= 6.5e-4), so the layer is purely cap/yield-governed.
    const double sigmaFastHi = 2.5 * sigmaLimit;
    if (evalDuctileCreepRates(sigmaFastHi, etaDiff, etaDislRef, etaQuartzRef).total() <= rate) {
        return std::min(cap, smoothMinP8(yield * inverseRate + PerzynaBackgroundEta, cap));
    }

    double hi = sigmaFastHi;
    if (etaDiff > 0.0) hi = std::min(hi, 2.0 * etaDiff * rate);
    if (etaQuartzRef > 0.0 && etaQuartzRef < ActiveMechanismCeiling) {
        hi = std::min(hi, (2.0 * etaQuartzRef * ReferenceStrain * quartzRoot4) * (1.0 + 1.0e-12));
    }
    double sigma = hi;
    if (etaDislRef > 0.0 && etaDislRef < ActiveMechanismCeiling) {
        const double sigmaDisl = 2.0 * etaDislRef * dislStrainFactor * rate;
        if (sigmaDisl < sigma) sigma = sigmaDisl;
    }

    double lo = 0.0;
    constexpr int MaxIters = 16;
    for (int it = 0; it < MaxIters; ++it) {
        const DuctileCreepRates r = evalDuctileCreepRates(sigma, etaDiff, etaDislRef, etaQuartzRef);
        const double res = r.total() - rate;
        if (std::abs(res) <= 1.0e-12 * rate) break;
        if (res > 0.0) {
            if (sigma < hi) hi = sigma;
        } else {
            if (sigma > lo) lo = sigma;
        }
        const double denom = r.stressWeightedDeriv();
        double next = (denom > 0.0 && std::isfinite(res) && std::isfinite(denom))
            ? sigma - sigma * (res / denom)
            : 0.5 * (lo + hi);
        if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
        if (std::abs(next - sigma) <= 1.0e-13 * sigma) {
            sigma = next;
            break;
        }
        sigma = next;
    }
    return std::min(cap, smoothMinP8(smoothMinP8(sigma * inverseRate, cap), yield * inverseRate + PerzynaBackgroundEta));
}

double basalLidViscosity() {
    // Wet olivine dislocation creep at the base of a representative 95 km oceanic plate
    // (Hirth & Kohlstedt 2003 Table 1; Stein & Stein 1992 GDH1).
    constexpr double BasePressurePa = petrology::MantleDensity * physics::Gravity * ReferencePlateDepthM;
    const auto row = tempStrengthAt(petrology::PrimordialSolidusK);
    return std::min(MaxProfileEta,
                    row.wetDislEta0 * core::exact::exp(BasePressurePa * WetOlivineActVol
                                                 / (StressExponent * physics::MolarGasConstant * petrology::PrimordialSolidusK)));
}

double lidRootViscosity(double cratonShare) {
    // Sub-Moho lithospheric mantle root midpoint temperature (1073.15 K = 800 C;
    // Conrad & Molnar 1997 §3.2; Stein & Stein 1992 GDH1 ~95 km oceanic equilibrium;
    // Jordan 1978 cratonic shields) with Hirth & Kohlstedt (1996, 2003) wet-to-dry olivine stiffening.
    constexpr double MidRootKelvin = 1073.15;
    constexpr double RootPressurePa = petrology::MantleDensity * physics::Gravity * ReferencePlateDepthM;
    const auto row = tempStrengthAt(MidRootKelvin);
    const double wetEta = std::min(MaxProfileEta,
                                   row.wetDislEta0 * core::exact::exp(RootPressurePa * WetOlivineActVol
                                                                / (StressExponent * physics::MolarGasConstant * MidRootKelvin)));
    const double dryEta = std::min(MaxProfileEta,
                                   row.dryDislEta0 * core::exact::exp(RootPressurePa * DryOlivineActVol
                                                                / (StressExponent * physics::MolarGasConstant * MidRootKelvin)));
    return blendOlivineEta(wetEta, dryEta, std::clamp(cratonShare, 0.0, 1.0));
}

} // namespace derivean::rheology
