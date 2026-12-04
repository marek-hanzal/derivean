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
    // Low-temperature olivine Peierls plasticity with quadratic stress prefactor
    // (Evans & Goetze 1979; Kohlstedt et al. 1995; Mei et al. 2010 Eq. 4):
    //   eps_P = A_P (sigma / sigma_P0)^2 exp[-(E_P / R T) (1 - sigma / sigma_P0)^2]
    // Solving g(x) = 2 ln(x) - alpha (1 - x)^2 + ln(A_P / eps_ref) = 0 for x = sigma / sigma_P0 in (0, 1)
    // yields a unique, C^inf-smooth, strictly positive yield stress for all T > 0.
    constexpr double SigmaP0 = 8.5e9;
    constexpr double EpOverR = 540'000.0 / physics::MolarGasConstant;
    static const double LogRateRatio = core::exact::log(5.7e11 / ReferenceStrain);
    const double alpha = EpOverR / std::max(150.0, kelvin);
    double x = alpha > LogRateRatio ? std::max(0.05, 1.0 - std::sqrt(LogRateRatio / alpha)) : 0.05;
    for (int it = 0; it < 12; ++it) {
        const double omx = 1.0 - x;
        const double g = 2.0 * core::exact::log(x) - alpha * omx * omx + LogRateRatio;
        const double dg = 2.0 / x + 2.0 * alpha * omx;
        const double next = std::clamp(x - g / dg, 1.0e-12, 0.999999);
        if (std::abs(next - x) <= 1.0e-10 * x) { x = next; break; }
        x = next;
    }
    return std::max(0.0, SigmaP0 * x);
}

} // namespace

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
        std::array<TempStrengthRow, Count> result{};
        for (size_t i = 0; i < Count; ++i) {
            const double t = ColdK + double(i) * StepK;
            const double tFloor = std::max(250.0, t);
            result[i] = {
                std::min(MaxProfileEta, dryDislPref * core::exact::exp(DryDislActK / t)),
                std::min(MaxProfileEta, wetDislPref * core::exact::exp(WetDislActK / t)),
                std::min(MaxProfileEta, DryDiffPref * core::exact::exp(DryDiffActK / tFloor)),
                std::min(MaxProfileEta, WetDiffPref * core::exact::exp(WetDiffActK / tFloor)),
                std::min(MaxProfileEta, quartzPref * core::exact::exp(QuartzActK / tFloor)),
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
    return {flerp(lo.dryDislEta0, hi.dryDislEta0, f),
            flerp(lo.wetDislEta0, hi.wetDislEta0, f),
            flerp(lo.dryDiffEta0, hi.dryDiffEta0, f),
            flerp(lo.wetDiffEta0, hi.wetDiffEta0, f),
            flerp(lo.quartzEta, hi.quartzEta, f),
            flerp(lo.peierlsYield, hi.peierlsYield, f)};
}

double strainFactor(double rate) {
    constexpr int Octaves = 24;
    constexpr int Intervals = 32;
    constexpr double tableRange = double(1u << Octaves);
    const double reduced = rate / MinimumStrain;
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

// Solves the exact strictly-increasing, strictly-convex shared-stress composite creep equation
//   f(sigma) = eps_diff(sigma) + eps_disl(sigma) + eps_quartz(sigma) - rate = 0
// on (0, sigmaLimit) via safeguarded Newton-Raphson (typically 2-5 iterations to < 1e-12 residual).
// Fast-paths brittle-yielding and rigid-capped layers without running Newton.
double solveCappedDuctileViscosity(double rate, double inverseRate, double cap, double yield,
                                   double etaDiff, double etaDislRef, double etaQuartzRef,
                                   double dislStrainFactor, double quartzRoot4) {
    const double sigmaCap = 2.0 * cap * rate;
    const double sigmaLimit = std::min(yield, sigmaCap);
    if (!(sigmaLimit > 0.0)) return 0.0;

    // Exact fast-path: if ductile creep at sigmaLimit produces strain rate <= rate, then
    // sigma_ductile* >= sigmaLimit strictly and the layer is capped/yielding without Newton.
    if (evalDuctileCreepRates(sigmaLimit, etaDiff, etaDislRef, etaQuartzRef).total() <= rate) {
        return std::min(yield * inverseRate, cap);
    }

    double hi = sigmaLimit;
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
    return std::min(sigma * inverseRate, cap);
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
    // Lower-lid midpoint temperature (1350 K; Conrad & Molnar 1997 §3.2) with natural
    // Hirth & Kohlstedt (1996, 2003) wet-to-dry olivine dehydration stiffening on cratonic keels.
    constexpr double MidRootKelvin = 1350.0;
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
