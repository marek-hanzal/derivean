// Lithospheric yield-strength envelope (686 lines): unified 2 K L1 lookup for Hirth & Kohlstedt (2003)
// dry/wet olivine dislocation (n = 3.5) & diffusion (n = 1) creep, Gleason & Tullis (1995) wet quartzite
// creep (n = 4.0) with exact shared-stress composite Newton-Raphson solving, exact Mei et al. (2010)
// Peierls plasticity, Byerlee (1978) friction, Buck (2004) magma-dike tension, and Bercovici & Ricard (2014)
// grain-size damage kinetics.
#include "sphere/fn/LidStrength.hpp"

#include "astronomy/constant/Sky.hpp"
#include "chronology/constant/Timeline.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "petrology/constant/Crust.hpp"
#include "sphere/fn/LidMomentum.hpp"
#include "sphere/fn/SphereSlabPath.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double ReferenceStrain = 1.0e-15;
constexpr double MinimumStrain = 1.0e-18;
// Rigid plate interior ceiling from LidStrength.hpp (Flesch et al. 2000; Rudi et al. 2020).
constexpr double MaximumViscosity = MaximumLithosphereViscosity;
// Stein & Stein (1992) GDH1 equilibrium oceanic plate thickness (95 km), used for basal/root
// lithostatic pressure evaluation in basalLidViscosity() and lidRootViscosity().
constexpr double ReferencePlateDepthM = 95'000.0;
// Hirth & Kohlstedt (2003) Table 1 olivine dislocation & diffusion creep parameters (constant-C_OH rows):
//   Dry dislocation: A = 1.1e5 MPa^-3.5 s^-1, n = 3.5, E* = 530 kJ/mol, V* = 18e-6 m^3/mol.
//   Wet dislocation (const C_OH = 1000 H/10^6 Si, r = 1.2): A = 90 MPa^-3.5 s^-1, n = 3.5,
//     E* = 480 kJ/mol, V* = 11e-6 m^3/mol (Hirth & Kohlstedt 1996, 2003 Table 1).
//   Dry diffusion (p = 3): A = 1.5e9 MPa^-1 um^3 s^-1, E* = 375 kJ/mol, V* = 6e-6 m^3/mol.
//   Wet diffusion (const C_OH = 1000 H/10^6 Si, r = 1, p = 3): A = 1.0e6 MPa^-1 um^3 s^-1,
//     E* = 335 kJ/mol, V* = 4e-6 m^3/mol.
constexpr double StressExponent = 3.5;
constexpr double StrainExponent = 1.0 / StressExponent - 1.0;
constexpr double DryOlivineActVol = 18.0e-6;
constexpr double WetOlivineActVol = 11.0e-6;
constexpr double DryDiffActVol = 6.0e-6;
constexpr double WetDiffActVol = 4.0e-6;
// Gleason & Tullis (1995) wet quartzite dislocation creep:
//   A = 1.1e-4 MPa^-4 s^-1 (= 1.1e-28 Pa^-4 s^-1), n = 4.0, Q = 223 kJ/mol.
constexpr double QuartzStressExponent = 4.0;
// Buck (2004); Bialas et al. (2010): hydrostatic basaltic magma column inside a vertical dike
// (BasaltLiquidDensityKgM3 = 2691 kg/m³, Lange & Carmichael 1987) reduces effective extensional
// stress across felsic continental crust (FelsicDensity = 2835 kg/m³, Christensen & Mooney 1995)
// to the hydrostatic density-contrast ratio (rho_felsic - rho_melt) / rho_felsic (~0.0508).
constexpr double MagmaDikeTensionRatio = (petrology::FelsicDensity - petrology::BasaltLiquidDensityKgM3) / petrology::FelsicDensity;
// Bercovici & Ricard (2014) Methods; Hiraga et al. (2010); Austin & Evans (2007) Eq. 3:
//   Grain-boundary surface energy gamma = 1.0 J/m^2, damage work partitioning fraction f = 1e-3,
//   intact lithospheric grain size d_0 = 1 mm, mylonitic grain size d_min = 10 um,
//   stereological polycrystalline grain-boundary area per unit volume S_v = pi / (2 d)
//   (Austin & Evans 2007 Eq. 3), Zener-pinned coarsening exponent q = 4, activation energy
//   E_g = 300 kJ/mol, pinned coarsening diffusivity G_I0 = 3e-9 m^4/s (~66 Myr at 894 K).
constexpr double GrainBoundaryEnergyJm2 = 1.0;
constexpr double DamageWorkPartitionF = 1.0e-3;
constexpr double IntactGrainDiamM = 1.0e-3;
constexpr double MyloniteGrainDiamM = 1.0e-5;
constexpr double IntactGrainDiamUm = IntactGrainDiamM * 1.0e6;
constexpr double GrainSurfaceFactor = 0.5 * std::numbers::pi; // Austin & Evans (2007) Eq. 3: S_v = (pi/2)/d
constexpr double GrainGrowthExponent = 4.0;
constexpr double GrainGrowthActJ = 300'000.0;
constexpr double GrainGrowthG0M4S = 3.0e-9;
constexpr double MaxProfileEta = 1.0e30;
// Inactive-mechanism threshold below float(MaxProfileEta) = 1.0e30f (~1.000000015e30 in double);
// active crustal wet quartzite viscosities at T >= 250 K stay <= 8e28 Pa s.
constexpr double ActiveMechanismCeiling = 0.5 * MaxProfileEta;

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

// Byerlee (1978) + Brace & Kohlstedt (1980) Eq. 1 / Anderson (1951): piecewise frictional shear
// strength tau_f = min(0.85 * sv', 50 MPa + 0.60 * sv') projected to maximum thrust shear stress
// tau_max = (sigma_1 - sigma_3) / 2 = tau_f * sqrt(K_p), where sqrt(K_p) = sqrt(1 + mu^2) + mu.
// Multiplying by Anderson's 1 / K_p = (1 - sin phi)/(1 + sin phi) in extension recovers exact
// normal-faulting maximum shear stress tau_f / sqrt(K_p).
inline double byerleeThrustShearStressPa(double effectiveVerticalPa) {
    const double sv = std::max(0.0, effectiveVerticalPa);
    const double sqrtKpLow = std::sqrt(1.0 + petrology::ByerleeLowFriction * petrology::ByerleeLowFriction) + petrology::ByerleeLowFriction;
    const double sqrtKpHigh = std::sqrt(1.0 + petrology::ByerleeHighFriction * petrology::ByerleeHighFriction) + petrology::ByerleeHighFriction;
    return std::min(petrology::ByerleeLowFriction * sv * sqrtKpLow,
                    (petrology::ByerleeHighCohesionPa + petrology::ByerleeHighFriction * sv) * sqrtKpHigh);
}

// Anderson (1951) / Brace & Kohlstedt (1980) / Turcotte & Schubert (2014) Eq. 8.33:
// exact three-regime Mohr-Coulomb maximum shear stress ratios relative to thrust faulting
// at Byerlee internal friction mu = 0.60:
//   thrust      (ext = 0.0): 1.0                                      (tau_f * sqrt(K_p))
//   strike-slip (ext = 0.5): 1 / (sqrt(1 + mu^2) * sqrt(K_p)) ~ 0.486 (tau_f * cos(phi))
//   normal      (ext = 1.0): (1 - sin phi) / (1 + sin phi)    ~ 0.321 (tau_f / sqrt(K_p))
inline double andersonStrikeSlipRatioFor(double internalFriction) {
    const double mu = std::max(0.0, internalFriction);
    const double hypot = std::sqrt(1.0 + mu * mu);
    const double sqrtKp = hypot + mu;
    return std::clamp(1.0 / (hypot * sqrtKp), 0.15, 1.0);
}

inline double andersonExtensionRatioFor(double internalFriction) {
    const double mu = std::max(0.0, internalFriction);
    const double sinPhi = mu / std::sqrt(1.0 + mu * mu);
    return std::clamp((1.0 - sinPhi) / (1.0 + sinPhi), 0.15, 1.0);
}

inline uint32_t encodeMetaValid(double magmaAssist, double andersonExt, bool damaged) {
    const uint32_t qAssist = uint32_t(std::lround(std::clamp(magmaAssist, 0.0, 1.0) * 32767.0));
    const uint32_t qExt = uint32_t(std::lround(std::clamp(andersonExt, 0.0, 1.0) * 32767.0));
    return 1u | (qAssist << 1) | (qExt << 16) | (damaged ? (1u << 31) : 0u);
}

inline bool decodeMetaDamaged(uint32_t valid) {
    return (valid & (1u << 31)) != 0u;
}

inline double decodeMagmaAssist(uint32_t valid) {
    return double((valid >> 1) & 0x7FFFu) * (1.0 / 32767.0);
}

inline double decodeAndersonExt(uint32_t valid) {
    return double((valid >> 16) & 0x7FFFu) * (1.0 / 32767.0);
}

inline double effectiveExtensionRatio(const LidStrengthMeta& meta, double extensionShare) {
    const double ext = std::clamp(extensionShare, 0.0, 1.0);
    const double baseExt = decodeAndersonExt(meta.valid);
    static const double strikeSlipRatio = andersonStrikeSlipRatioFor(petrology::ByerleeHighFriction);
    if (ext <= 0.5) return flerp(1.0, strikeSlipRatio, 2.0 * ext);
    const double extOnly = 2.0 * (ext - 0.5);
    const double assist = decodeMagmaAssist(meta.valid);
    const double normalTarget = assist > 0.0
        ? flerp(baseExt, std::min(baseExt, MagmaDikeTensionRatio), assist)
        : baseExt;
    return flerp(strikeSlipRatio, normalTarget, extOnly);
}

// Axial-to-second-invariant viscosity prefactor at ReferenceStrain (Ranalli 1995 Eq. 4.24;
// Gerya 2010 Eq. 6.13): eta = (1/2) * (2 / (3^((n+1)/2) * A_Pa))^(1/n) * eps_ref^(1/n - 1).
double dislocationPrefactorPaS(double aMpa, double n, double fugacityFactor = 1.0) {
    const double aPa = aMpa * core::exact::pow(1.0e-6, n) * fugacityFactor;
    const double tensorFactor = 2.0 / (core::exact::pow(3.0, 0.5 * (n + 1.0)) * aPa);
    return 0.5 * core::exact::pow(tensorFactor, 1.0 / n) * core::exact::pow(ReferenceStrain, 1.0 / n - 1.0);
}

double logGrainSpan() {
    static const double value = core::exact::log(IntactGrainDiamM / MyloniteGrainDiamM);
    return value;
}

struct TempStrengthRow {
    double dryDislEta0{};
    double wetDislEta0{};
    double dryDiffEta0{};
    double wetDiffEta0{};
    double quartzEta{};
    double peierlsYield{};
};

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

inline double blendOlivineEta(double wetEta, double dryEta, double craton) {
    if (craton <= 0.0) return wetEta;
    if (craton >= 1.0) return dryEta;
    return core::approx::exp(flerp(core::approx::log(wetEta), core::approx::log(dryEta), craton));
}

struct DuctileCreepRates {
    double diff{};
    double disl{};
    double quartz{};
    double total() const { return diff + disl + quartz; }
    // Exact stress-weighted derivative: sigma * d(eps_total)/d(sigma) = 1*e_diff + 3.5*e_disl + 4.0*e_quartz.
    double stressWeightedDeriv() const {
        return diff + StressExponent * disl + QuartzStressExponent * quartz;
    }
};

// Exact shared-stress parallel composite creep strain rate (Ranalli 1995 §4.2; Hirth & Kohlstedt 2003
// Table 1; Gleason & Tullis 1995):
//   eps_ductile(sigma) = sigma / (2 * eta_diff)
//                      + eps_0 * (sigma / (2 * eta_disl,0 * eps_0))^3.5
//                      + eps_0 * (sigma / (2 * eta_quartz,0 * eps_0))^4.0
// Uses only multiplications and IEEE-754 exact std::sqrt (zero transcendentals, bit-deterministic).
inline DuctileCreepRates evalDuctileCreepRates(double stressPa, double etaDiff,
                                               double etaDislRef, double etaQuartzRef) {
    DuctileCreepRates r{};
    if (!(stressPa > 0.0)) return r;
    r.diff = etaDiff > 0.0 ? (stressPa / (2.0 * etaDiff)) : std::numeric_limits<double>::infinity();
    if (etaDislRef > 0.0 && etaDislRef < ActiveMechanismCeiling) {
        const double u = stressPa / (2.0 * etaDislRef * ReferenceStrain);
        // u^3.5 overflows double near u ~ 1e88; u >= 1e40 already exceeds 1e125 s^-1.
        r.disl = u < 1.0e40
            ? ReferenceStrain * (u * u * u * std::sqrt(u))
            : std::numeric_limits<double>::infinity();
    } else if (!(etaDislRef > 0.0)) {
        r.disl = std::numeric_limits<double>::infinity();
    }
    if (etaQuartzRef > 0.0 && etaQuartzRef < ActiveMechanismCeiling) {
        const double v = stressPa / (2.0 * etaQuartzRef * ReferenceStrain);
        const double v2 = v * v;
        r.quartz = v < 1.0e40
            ? ReferenceStrain * (v2 * v2)
            : std::numeric_limits<double>::infinity();
    } else if (!(etaQuartzRef > 0.0)) {
        r.quartz = std::numeric_limits<double>::infinity();
    }
    return r;
}

// Solves the exact strictly-increasing, strictly-convex shared-stress composite creep equation
//   f(sigma) = eps_diff(sigma) + eps_disl(sigma) + eps_quartz(sigma) - rate = 0
// on (0, sigmaLimit) via safeguarded Newton-Raphson (typically 2-5 iterations to < 1e-12 residual).
// Fast-paths brittle-yielding and rigid-capped layers without running Newton.
inline double solveCappedDuctileViscosity(double rate, double inverseRate, double cap, double yield,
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

} // namespace

void prepareLidStrengthProfileInto(double surfaceKelvin, double thicknessM, double friction,
                                   LidStrengthMeta& meta, LidStrengthLayers& layers,
                                   double cratonShare, double damage, double baseKelvin,
                                   double felsicM, double minMaxViscosity,
                                   double inheritedFaultYieldShare, double plumeAnomalyK) {
    if (thicknessM <= 0.0) {
        meta = {};
        return;
    }
    constexpr int Layers = 8;
    const double craton = std::clamp(cratonShare, 0.0, 1.0);
    const double dmg = std::clamp(damage, 0.0, 1.0);
    const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max({baseKelvin, surfaceKelvin, 150.0}));
    // Reuss (1929) series compliance cap between intact plate interior (MaximumLithosphereViscosity,
    // scaled on dehydrated cratons by the exact Hirth & Kohlstedt 2003 dry/wet olivine contrast)
    // and mature fault zone evaluated at ReferenceStrain (Gao & Wang 2014: 15 MPa / (2 * 1e-15 s^-1) = 7.5e21 Pa s).
    constexpr double FaultZoneCapPaS = MegathrustShearStressPa / (2.0 * ReferenceStrain);
    const double cratonDehydrationRatio = craton > 0.0
        ? (lidRootViscosity(craton) / lidRootViscosity(0.0))
        : 1.0;
    const double baseCap = std::max(MaximumViscosity, minMaxViscosity) * cratonDehydrationRatio;
    const double localCap = 1.0 / ((1.0 - dmg) / baseCap + dmg / FaultZoneCapPaS);
    meta.localMaxViscosity = float(std::min(MaxProfileEta, localCap));

    // Physical grain-size reduction (d / d_0)^3 = exp(-3 * dmg * ln(d_0 / d_min)) entering
    // Hirth & Kohlstedt (2003) Table 1 Coble diffusion creep (p = 3; Bercovici & Ricard 2014).
    const double grainCubeScale = dmg > 0.0 ? core::approx::exp(-3.0 * logGrainSpan() * dmg) : 1.0;

    // Unified brittle weakening from intact Byerlee (1978) strength down to physical fault-gouge
    // friction MinFaultFriction = 0.04 (Saffer & Tobin 2011; Gao & Wang 2014; Li & Gurnis 2024).
    const double effFriction = std::max(0.0, friction);
    const double poreFactor = effFriction / petrology::ByerleeHighFriction;
    const double frictionFloorShare = std::min(1.0, petrology::MinFaultFriction / std::max(petrology::MinFaultFriction, effFriction));
    const double brittleDamageWeakening = flerp(1.0, frictionFloorShare, dmg);
    const double brittleKeep = std::min(brittleDamageWeakening,
                                        std::clamp(inheritedFaultYieldShare, frictionFloorShare, 1.0));
    const double intactBlend = frictionFloorShare < 1.0
        ? (brittleKeep - frictionFloorShare) / (1.0 - frictionFloorShare)
        : 1.0;
    const double crustDepth = std::max(0.0, felsicM);
    constexpr double LithoGradPaPerM = mantle::MantleDensity * physics::Gravity;
    constexpr double InvDislDenom = 1.0 / (StressExponent * physics::MolarGasConstant);
    constexpr double InvGasConst = 1.0 / physics::MolarGasConstant;
    const double sqrtKpGouge = std::sqrt(1.0 + petrology::MinFaultFriction * petrology::MinFaultFriction) + petrology::MinFaultFriction;
    float minEtaDisl = std::numeric_limits<float>::infinity();
    float minEtaDiff = std::numeric_limits<float>::infinity();
    float minEtaQuartz = std::numeric_limits<float>::infinity();
    float minYield = std::numeric_limits<float>::infinity();
    for (int layer = 0; layer < Layers; ++layer) {
        const double depthShare = (layer + 0.5) / Layers;
        const double z = thicknessM * depthShare;
        const double temp = flerp(surfaceKelvin, lidBaseK, depthShare);
        const double tFloor = std::max(250.0, temp);
        const double pressurePa = LithoGradPaPerM * z;
        const auto row = tempStrengthAt(temp);
        // Hirth & Kohlstedt (2003) Table 1 pressure activation term exp(P V* / (n R T)):
        // dehydrated cratonic keels follow dry olivine while oceanic/mobile mantle follows wet olivine.
        double etaDisl = 0.0;
        double etaDiff = 0.0;
        if (craton <= 0.0) {
            etaDisl = std::min(MaxProfileEta, row.wetDislEta0 * core::approx::exp(pressurePa * WetOlivineActVol * InvDislDenom / tFloor));
            etaDiff = std::min(MaxProfileEta, row.wetDiffEta0 * grainCubeScale * core::approx::exp(pressurePa * WetDiffActVol * InvGasConst / tFloor));
        } else if (craton >= 1.0) {
            etaDisl = std::min(MaxProfileEta, row.dryDislEta0 * core::approx::exp(pressurePa * DryOlivineActVol * InvDislDenom / tFloor));
            etaDiff = std::min(MaxProfileEta, row.dryDiffEta0 * grainCubeScale * core::approx::exp(pressurePa * DryDiffActVol * InvGasConst / tFloor));
        } else {
            const double wDisl = std::min(MaxProfileEta, row.wetDislEta0 * core::approx::exp(pressurePa * WetOlivineActVol * InvDislDenom / tFloor));
            const double dDisl = std::min(MaxProfileEta, row.dryDislEta0 * core::approx::exp(pressurePa * DryOlivineActVol * InvDislDenom / tFloor));
            const double wDiff = std::min(MaxProfileEta, row.wetDiffEta0 * grainCubeScale * core::approx::exp(pressurePa * WetDiffActVol * InvGasConst / tFloor));
            const double dDiff = std::min(MaxProfileEta, row.dryDiffEta0 * grainCubeScale * core::approx::exp(pressurePa * DryDiffActVol * InvGasConst / tFloor));
            etaDisl = blendOlivineEta(wDisl, dDisl, craton);
            etaDiff = blendOlivineEta(wDiff, dDiff, craton);
        }
        // Keep olivine dislocation creep (n = 3.5; Hirth & Kohlstedt 2003), Newtonian Coble
        // diffusion creep (n = 1; Hirth & Kohlstedt 2003), and wet quartzite dislocation creep
        // (n = 4.0; Gleason & Tullis 1995) separate for exact shared-stress composite solving,
        // and keep intact Byerlee yield separate from fault-gouge friction.
        const double etaQuartz = (z < crustDepth) ? std::min(MaxProfileEta, row.quartzEta) : MaxProfileEta;
        const double tauIntact = std::min(byerleeThrustShearStressPa(poreFactor * pressurePa), row.peierlsYield);
        const double tauGouge = std::min(tauIntact, std::min(petrology::MinFaultFriction * pressurePa * sqrtKpGouge, row.peierlsYield * brittleKeep));
        const float fDisl = float(std::min(MaxProfileEta, etaDisl));
        const float fDiff = float(std::min(MaxProfileEta, etaDiff));
        const float fQuartz = float(std::min(MaxProfileEta, etaQuartz));
        const float fIntact = float(std::max(0.0, tauIntact));
        const float fGouge = float(std::max(0.0, tauGouge));
        layers.etaDisl[size_t(layer)] = fDisl;
        layers.etaDiff[size_t(layer)] = fDiff;
        layers.etaQuartz[size_t(layer)] = fQuartz;
        layers.yieldIntact[size_t(layer)] = fIntact;
        layers.yieldGouge[size_t(layer)] = fGouge;
        if (fDisl < minEtaDisl) minEtaDisl = fDisl;
        if (fDiff < minEtaDiff) minEtaDiff = fDiff;
        if (fQuartz < minEtaQuartz) minEtaQuartz = fQuartz;
        const float fYieldBound = float(flerp(double(fGouge), double(fIntact), intactBlend));
        if (fYieldBound < minYield) minYield = fYieldBound;
    }
    // Buck (2004); Bialas et al. (2010): sub-continental thermal excess above MantlePlumeExcessK
    // (Davies 1988; Sleep 1990) generates a buoyant basaltic magma column of height
    // (effAnomalyK - MantlePlumeExcessK) / SilicateSolidusDepthSlope (Nikolaou et al. 2019 Eq. A6)
    // cutting continental crust of thickness crustDepth.
    const double effAnomalyK = std::max(plumeAnomalyK, std::max(0.0, baseKelvin - mantle::PrimordialSolidusK));
    double magmaAssist = 0.0;
    if (crustDepth > 0.0 && effAnomalyK > mantle::MantlePlumeExcessK) {
        const double meltColumnM = (effAnomalyK - mantle::MantlePlumeExcessK) / mantle::SilicateSolidusDepthSlope;
        magmaAssist = std::clamp(meltColumnM / crustDepth, 0.0, 1.0);
    }
    meta.minEtaDisl = minEtaDisl;
    meta.minEtaDiff = minEtaDiff;
    meta.minEtaQuartz = minEtaQuartz;
    meta.minYield = minYield;
    meta.intactBlend = float(intactBlend);
    meta.valid = encodeMetaValid(magmaAssist, andersonExtensionRatioFor(petrology::ByerleeHighFriction), dmg > 0.0);
}

LidStrengthProfile prepareLidStrengthProfile(double surfaceKelvin, double thicknessM, double friction,
                                             double cratonShare, double damage, double baseKelvin,
                                             double felsicM, double minMaxViscosity,
                                             double inheritedFaultYieldShare, double plumeAnomalyK) {
    LidStrengthProfile profile;
    prepareLidStrengthProfileInto(surfaceKelvin, thicknessM, friction, profile.meta, profile.layers,
                                  cratonShare, damage, baseKelvin, felsicM, minMaxViscosity,
                                  inheritedFaultYieldShare, plumeAnomalyK);
    return profile;
}

double lidViscosityForStrain(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                             double strainPerSecond, double extensionShare) {
    if (!meta.valid) return 0.0;
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double inverseRate = 0.5 / rate;
    const double cap = double(meta.localMaxViscosity);
    const double sigmaCap = 2.0 * cap * rate;
    const double anderson = effectiveExtensionRatio(meta, extensionShare);
    // Gouge friction (MinFaultFriction = 0.04) uses its own Mohr-Coulomb Anderson ratio (~0.923
    // in extension) rather than over-weakening by the intact mu = 0.60 ratio (~0.321).
    const double gougeStrike = andersonStrikeSlipRatioFor(petrology::MinFaultFriction);
    const double gougeExt = andersonExtensionRatioFor(petrology::MinFaultFriction);
    const double extClamped = std::clamp(extensionShare, 0.0, 1.0);
    const double gougeAnderson = extClamped <= 0.5
        ? flerp(1.0, gougeStrike, 2.0 * extClamped)
        : flerp(gougeStrike, gougeExt, 2.0 * (extClamped - 0.5));
    const double intactBlend = double(meta.intactBlend);
    // Bit-identical cap fast-path: conservative lower bound across all 8 layers without touching cold arrays.
    const double minYieldRatio = std::min(anderson, gougeAnderson);
    if (double(meta.minYield) * minYieldRatio >= sigmaCap
        && evalDuctileCreepRates(sigmaCap, double(meta.minEtaDiff),
                                 double(meta.minEtaDisl), double(meta.minEtaQuartz)).total() <= rate) {
        return cap;
    }
    const double factor = strainFactor(rate);
    const double quartzRoot4 = std::sqrt(std::sqrt(rate / ReferenceStrain));
    double sum = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double yield = flerp(double(layers.yieldGouge[size_t(layer)]) * gougeAnderson,
                                   double(layers.yieldIntact[size_t(layer)]) * anderson, intactBlend);
        sum += solveCappedDuctileViscosity(
            rate, inverseRate, cap, yield,
            double(layers.etaDiff[size_t(layer)]),
            double(layers.etaDisl[size_t(layer)]),
            double(layers.etaQuartz[size_t(layer)]),
            factor, quartzRoot4);
    }
    return sum * (1.0 / 8.0);
}

double lidViscosityForStrain(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare) {
    return lidViscosityForStrain(profile.meta, profile.layers, strainPerSecond, extensionShare);
}

void computeLidLengthSquaredBatch(int begin, int end, const double* cachedLid,
                                  const LidStrain* rates, const LidStrengthMeta* metas,
                                  const LidStrengthLayers* layers, double* outLengthSquared) {
    constexpr double InvJulianYear = 1.0 / astronomy::JulianYear;
    constexpr double InvBasalDrag = 1.0 / petrology::BasalDrag;
    for (int i = begin; i < end; ++i) {
        const double thickness = cachedLid[size_t(i)];
        if (thickness <= 0.0) {
            outLengthSquared[size_t(i)] = 0.0;
            continue;
        }
        const LidStrain& r = rates[size_t(i)];
        const double extShare = (r.strain > 1.0e-18)
            ? std::clamp(0.5 + 0.5 * (r.divergence / r.strain), 0.0, 1.0)
            : 0.5;
        const double visc = lidViscosityForStrain(metas[size_t(i)], layers[size_t(i)],
                                                  r.strain * InvJulianYear, extShare);
        outLengthSquared[size_t(i)] = thickness * visc * InvBasalDrag;
    }
}

LidPlasticResponse lidPlasticResponse(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                                      double strainPerSecond, double extensionShare) {
    if (!meta.valid || !(strainPerSecond > 0.0)) return {};
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double cap = double(meta.localMaxViscosity);
    const double sigmaCap = 2.0 * cap * rate;
    const double anderson = effectiveExtensionRatio(meta, extensionShare);
    const double gougeStrike = andersonStrikeSlipRatioFor(petrology::MinFaultFriction);
    const double gougeExt = andersonExtensionRatioFor(petrology::MinFaultFriction);
    const double extClamped = std::clamp(extensionShare, 0.0, 1.0);
    const double gougeAnderson = extClamped <= 0.5
        ? flerp(1.0, gougeStrike, 2.0 * extClamped)
        : flerp(gougeStrike, gougeExt, 2.0 * (extClamped - 0.5));
    const double intactBlend = double(meta.intactBlend);
    const bool damaged = decodeMetaDamaged(meta.valid);
    // Bit-identical cap fast-path on intact rock: conservative lower bound across all 8 layers.
    if (!damaged && double(meta.minYield) * std::min(anderson, gougeAnderson) >= sigmaCap) return {};
    double strainSum = 0.0;
    double workSum = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double yield = flerp(double(layers.yieldGouge[size_t(layer)]) * gougeAnderson,
                                   double(layers.yieldIntact[size_t(layer)]) * anderson, intactBlend);
        if (!damaged && yield >= sigmaCap) continue;
        // Exact shared-stress yield check: effStress < sigma_ductile*(rate) iff
        // evalDuctileCreepRates(effStress).total() < rate (matches lidViscosityForStrain exactly).
        const double effStress = damaged ? std::min(yield, sigmaCap) : yield;
        const double atDuctile = evalDuctileCreepRates(
            effStress,
            double(layers.etaDiff[size_t(layer)]),
            double(layers.etaDisl[size_t(layer)]),
            double(layers.etaQuartz[size_t(layer)])).total();
        if (atDuctile < rate) {
            const double atCap = (!damaged && cap > 0.0) ? (yield / (2.0 * cap)) : 0.0;
            const double excessRate = std::max(0.0, strainPerSecond - std::max(atCap, atDuctile));
            strainSum += excessRate;
            workSum += effStress * excessRate;
        }
    }
    return {strainSum * (1.0 / 8.0), workSum * (1.0 / 8.0)};
}

LidPlasticResponse lidPlasticResponse(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare) {
    return lidPlasticResponse(profile.meta, profile.layers, strainPerSecond, extensionShare);
}

LidDamageEvolution lidDamageEvolution(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                                      double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare) {
    const double old = std::clamp(currentDamage, 0.0, 1.0);
    const auto resp = lidPlasticResponse(meta, layers, strainPerSecond, extensionShare);
    const double baseExt = std::max(0.15, decodeAndersonExt(meta.valid));
    const double extRatio = effectiveExtensionRatio(meta, extensionShare);
    const double magmaWorkScale = std::min(1.0, extRatio / baseExt);
    // Exact Bercovici & Ricard (2014) / Austin & Evans (2007) Eq. 3 grain-size damage kinetics:
    //   Polycrystalline grain-boundary area per unit volume S_v = (pi/2)/d evolves via
    //   dS_v/dt = f * Psi / gamma - healing. In log-grain-size damage d = ln(d_0 / R) / ln(d_0 / d_min),
    //   the characteristic volumetric energy is W_0 = (pi/2) * gamma * ln(d_0 / d_min) / (f * d_0),
    //   and net grain-size reduction begins when deformational work exceeds static grain-growth healing.
    const double workScaleJm3 = (GrainSurfaceFactor * GrainBoundaryEnergyJm2 * logGrainSpan())
        / (DamageWorkPartitionF * IntactGrainDiamM);
    const double recoveryRate = lidDamageRecoveryPerYear(surfaceKelvin, baseKelvin);
    const double workFloorWm3 = (recoveryRate / astronomy::JulianYear) * workScaleJm3 * magmaWorkScale * (1.0 - old);
    const double netWorkWm3 = std::max(0.0, resp.plasticWorkWm3 - workFloorWm3);
    if (old == 0.0 && netWorkWm3 == 0.0)
        return {resp.plasticStrainPerSecond, resp.plasticWorkWm3, 0.0, 0.0, 0.0, 0.0};
    const double damageRate = (netWorkWm3 * astronomy::JulianYear / (workScaleJm3 * magmaWorkScale))
        * std::clamp(1.0 - magmaShare, 0.0, 1.0);
    const double totalRate = damageRate + recoveryRate;
    const double equilibrium = totalRate > 0.0 ? damageRate / totalRate : 0.0;
    const double next = dtYears > 0.0
        ? equilibrium + (old - equilibrium) * core::approx::exp(-totalRate * dtYears)
        : old;
    return {resp.plasticStrainPerSecond, resp.plasticWorkWm3, damageRate, recoveryRate, equilibrium, next};
}

LidDamageEvolution lidDamageEvolution(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare) {
    return lidDamageEvolution(profile.meta, profile.layers, strainPerSecond, extensionShare,
                              surfaceKelvin, baseKelvin, currentDamage, dtYears, magmaShare);
}

LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond,
                                  double cratonShare, double damage, double baseKelvin,
                                  double felsicM, double minMaxViscosity, double extensionShare,
                                  double inheritedFaultYieldShare, double plumeAnomalyK) {
    const auto profile = prepareLidStrengthProfile(surfaceKelvin, thicknessM, friction, cratonShare, damage,
                                                   baseKelvin, felsicM, minMaxViscosity, inheritedFaultYieldShare, plumeAnomalyK);
    if (!profile.meta.valid) return {};
    return {lidViscosityForStrain(profile, strainPerSecond, extensionShare),
            lidPlasticResponse(profile, strainPerSecond, extensionShare).plasticStrainPerSecond};
}

double basalLidViscosity() {
    // Wet olivine dislocation creep at the base of a representative 95 km oceanic plate
    // (Hirth & Kohlstedt 2003 Table 1; Stein & Stein 1992 GDH1).
    constexpr double BasePressurePa = mantle::MantleDensity * physics::Gravity * ReferencePlateDepthM;
    const auto row = tempStrengthAt(mantle::PrimordialSolidusK);
    return std::min(MaxProfileEta,
                    row.wetDislEta0 * core::exact::exp(BasePressurePa * WetOlivineActVol
                                                 / (StressExponent * physics::MolarGasConstant * mantle::PrimordialSolidusK)));
}

double lidRootViscosity(double cratonShare) {
    // Lower-lid midpoint temperature (1350 K; Conrad & Molnar 1997 §3.2) with natural
    // Hirth & Kohlstedt (1996, 2003) wet-to-dry olivine dehydration stiffening on cratonic keels.
    constexpr double MidRootKelvin = 1350.0;
    constexpr double RootPressurePa = mantle::MantleDensity * physics::Gravity * ReferencePlateDepthM;
    const auto row = tempStrengthAt(MidRootKelvin);
    const double wetEta = std::min(MaxProfileEta,
                                   row.wetDislEta0 * core::exact::exp(RootPressurePa * WetOlivineActVol
                                                                / (StressExponent * physics::MolarGasConstant * MidRootKelvin)));
    const double dryEta = std::min(MaxProfileEta,
                                   row.dryDislEta0 * core::exact::exp(RootPressurePa * DryOlivineActVol
                                                                / (StressExponent * physics::MolarGasConstant * MidRootKelvin)));
    return blendOlivineEta(wetEta, dryEta, std::clamp(cratonShare, 0.0, 1.0));
}

double lidDamageRecoveryPerYear(double surfaceKelvin, double baseKelvin) {
    // Bercovici & Ricard (2014) Methods; Hiraga et al. (2010): Zener-pinned two-phase olivine-pyroxene
    // grain growth d(R^q)/dt = G_I0 * exp(-E_g / (R_gas * T_mid)), q = 4, E_g = 300 kJ/mol,
    // G_I0 = 3e-9 m^4/s, giving log-grain-size healing rate G_I / (q * d_0^q * ln(d_0 / d_min)).
    constexpr double ActivationK = GrainGrowthActJ / physics::MolarGasConstant;
    constexpr double D0PowQ = IntactGrainDiamM * IntactGrainDiamM * IntactGrainDiamM * IntactGrainDiamM;
    const double prefactorPerYear = (GrainGrowthG0M4S * astronomy::JulianYear)
        / (GrainGrowthExponent * D0PowQ * logGrainSpan());
    const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max({baseKelvin, surfaceKelvin, 150.0}));
    const double midpointK = std::max(150.0, 0.5 * (std::max(surfaceKelvin, 0.0) + lidBaseK));
    return prefactorPerYear * core::approx::exp(-ActivationK / midpointK);
}

} // namespace derivean::sim
