#pragma once

#include "core/fn/Approx.hpp"
#include "petrology/constant/Crust.hpp"
#include "rheology/fn/LidStrength.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::rheology {

inline constexpr double ReferenceStrain = 1.0e-15;
inline constexpr double MinimumStrain = 1.0e-18;
// Rigid plate interior ceiling from LidStrength.hpp (Flesch et al. 2000; Rudi et al. 2020).
inline constexpr double MaximumViscosity = MaximumLithosphereViscosity;
// Stein & Stein (1992) GDH1 equilibrium oceanic plate thickness (95 km), used for basal/root
// lithostatic pressure evaluation in basalLidViscosity() and lidRootViscosity().
inline constexpr double ReferencePlateDepthM = 95'000.0;
// Hirth & Kohlstedt (2003) Table 1 olivine dislocation & diffusion creep parameters (constant-C_OH rows).
inline constexpr double StressExponent = 3.5;
inline constexpr double StrainExponent = 1.0 / StressExponent - 1.0;
inline constexpr double DryOlivineActVol = 18.0e-6;
inline constexpr double WetOlivineActVol = 11.0e-6;
inline constexpr double DryDiffActVol = 6.0e-6;
inline constexpr double WetDiffActVol = 4.0e-6;
// Gleason & Tullis (1995) wet quartzite dislocation creep: n = 4.0, Q = 223 kJ/mol.
inline constexpr double QuartzStressExponent = 4.0;
// Buck (2004); Bialas et al. (2010): hydrostatic basaltic magma column inside a vertical dike.
inline constexpr double MagmaDikeTensionRatio =
    (petrology::FelsicDensity - petrology::BasaltLiquidDensityKgM3) / petrology::FelsicDensity;
// Bercovici & Ricard (2014) Methods; Hiraga et al. (2010); Austin & Evans (2007) Eq. 3.
inline constexpr double GrainBoundaryEnergyJm2 = 1.0;
inline constexpr double DamageWorkPartitionF = 1.0e-3;
inline constexpr double IntactGrainDiamM = 1.0e-3;
inline constexpr double MyloniteGrainDiamM = 1.0e-5;
inline constexpr double IntactGrainDiamUm = IntactGrainDiamM * 1.0e6;
inline constexpr double GrainSurfaceFactor = std::numbers::pi; // Austin & Evans (2007) Eq. 3: d_dot_red = -lambda * Psi * d^2 / (pi * gamma)
inline constexpr double GrainGrowthExponent = 4.0;
inline constexpr double GrainGrowthActJ = 300'000.0;
inline constexpr double GrainGrowthG0M4S = 3.0e-9;
inline constexpr double MaxProfileEta = 1.0e30;
// Inactive-mechanism threshold below float(MaxProfileEta) = 1.0e30f (~1.000000015e30 in double);
// active crustal wet quartzite viscosities at T >= 250 K stay <= 8e28 Pa s.
inline constexpr double ActiveMechanismCeiling = 0.5 * MaxProfileEta;
// Physical asthenospheric Perzyna viscous background (Spiegelman et al. 2016 §2.2):
// guarantees strictly positive tangent hardening d(tau)/d(eps) >= 2 * PerzynaBackgroundEta > 0
// at extreme rift strain rates (< 0.15% of FaultZoneCapPaS at ReferenceStrain).
inline constexpr double PerzynaBackgroundEta = 1.0e19;

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

// Smooth C^infty p=8 power-mean minimum (a^-8 + b^-8)^(-1/8) using only multiplications and
// IEEE-754 exact std::sqrt. Regularizes sharp Bingham rigid-cap/yield knees (Spiegelman et al. 2016;
// Rudi et al. 2020) smoothly across the transition while staying exact once a/b >= 8 (r^8 <= 6e-8).
inline double smoothMinP8(double a, double b) noexcept {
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

// Anderson (1951) / Brace & Kohlstedt (1980) / Turcotte & Schubert (2014) Eq. 8.33:
// exact three-regime Mohr-Coulomb maximum shear stress ratios relative to thrust faulting.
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

// Hoisted exact IEEE-754 Mohr-Coulomb constants (avoids repeated std::sqrt per cell/pass).
inline const double SqrtKpByerleeLow =
    std::sqrt(1.0 + petrology::ByerleeLowFriction * petrology::ByerleeLowFriction) + petrology::ByerleeLowFriction;
inline const double SqrtKpByerleeHigh =
    std::sqrt(1.0 + petrology::ByerleeHighFriction * petrology::ByerleeHighFriction) + petrology::ByerleeHighFriction;
inline const double SqrtKpGouge =
    std::sqrt(1.0 + petrology::MinFaultFriction * petrology::MinFaultFriction) + petrology::MinFaultFriction;
inline const double ByerleeHighStrikeSlipRatio = andersonStrikeSlipRatioFor(petrology::ByerleeHighFriction);
inline const double ByerleeHighExtensionRatio = andersonExtensionRatioFor(petrology::ByerleeHighFriction);
inline const double GougeStrikeSlipRatio = andersonStrikeSlipRatioFor(petrology::MinFaultFriction);
inline const double GougeExtensionRatio = andersonExtensionRatioFor(petrology::MinFaultFriction);

// Byerlee (1978) + Brace & Kohlstedt (1980) Eq. 1 / Anderson (1951): piecewise frictional shear
// strength tau_f = min(0.85 * sv', 50 MPa + 0.60 * sv') projected to maximum thrust shear stress
// tau_max = (sigma_1 - sigma_3) / 2 = tau_f * sqrt(K_p), where sqrt(K_p) = sqrt(1 + mu^2) + mu.
inline double byerleeThrustShearStressPa(double effectiveVerticalPa) {
    const double sv = std::max(0.0, effectiveVerticalPa);
    return std::min(petrology::ByerleeLowFriction * sv * SqrtKpByerleeLow,
                    (petrology::ByerleeHighCohesionPa + petrology::ByerleeHighFriction * sv) * SqrtKpByerleeHigh);
}

inline uint32_t encodeMetaValid(double magmaAssist, double andersonExt, bool damaged) {
    const uint32_t qAssist = uint32_t(std::lround(std::clamp(magmaAssist, 0.0, 1.0) * 32767.0));
    const uint32_t qExt = uint32_t(std::lround(std::clamp(andersonExt, 0.0, 1.0) * 32767.0));
    return 1u | (qAssist << 1) | (qExt << 16) | (damaged ? (1u << 31) : 0u);
}

inline bool decodeMetaDamaged(uint32_t valid) { return (valid & (1u << 31)) != 0u; }
inline double decodeMagmaAssist(uint32_t valid) { return double((valid >> 1) & 0x7FFFu) * (1.0 / 32767.0); }
inline double decodeAndersonExt(uint32_t valid) { return double((valid >> 16) & 0x7FFFu) * (1.0 / 32767.0); }

// Strictly monotone C^1 Fritsch-Carlson cubic Hermite blend through the exact Anderson (1951)
// thrust (ext=0), strike-slip (ext=0.5), and normal-fault (ext=1) yield ratios, with zero endpoint
// slopes at ext=0 and ext=1 so the clamp at |div/eps_II| = 1/sqrt(3) is C^1-smooth without overshoot.
inline double smoothAndersonBlend(double yThrust, double yStrike, double yNormal, double ext) noexcept {
    const double t = std::clamp(ext, 0.0, 1.0);
    const double d0 = yStrike - yThrust;
    const double d1 = yNormal - yStrike;
    const double mMid = (d0 * d1 > 0.0) ? (2.0 * d0 * d1) / (d0 + d1) : 0.0;
    const auto hermite = [](double a, double b, double ma, double mb, double u) noexcept {
        const double u2 = u * u, u3 = u2 * u;
        return (2.0 * u3 - 3.0 * u2 + 1.0) * a + (u3 - 2.0 * u2 + u) * ma
             + (-2.0 * u3 + 3.0 * u2) * b + (u3 - u2) * mb;
    };
    return t <= 0.5
        ? hermite(yThrust, yStrike, 0.0, mMid, 2.0 * t)
        : hermite(yStrike, yNormal, mMid, 0.0, 2.0 * (t - 0.5));
}

inline double effectiveExtensionRatio(const LidStrengthMeta& meta, double extensionShare) {
    const double baseExt = decodeAndersonExt(meta.valid);
    const double assist = decodeMagmaAssist(meta.valid);
    const double normalTarget = assist > 0.0
        ? flerp(baseExt, std::min(baseExt, MagmaDikeTensionRatio), assist)
        : baseExt;
    return smoothAndersonBlend(1.0, ByerleeHighStrikeSlipRatio, normalTarget, extensionShare);
}

inline double blendOlivineEta(double wetEta, double dryEta, double craton) {
    if (craton <= 0.0) return wetEta;
    if (craton >= 1.0) return dryEta;
    return core::approx::exp(flerp(core::approx::log(wetEta), core::approx::log(dryEta), craton));
}

struct TempStrengthRow {
    double dryDislEta0{};
    double wetDislEta0{};
    double dryDiffEta0{};
    double wetDiffEta0{};
    double quartzEta{};
    double peierlsYield{};
};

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
// Table 1; Gleason & Tullis 1995). Uses only multiplications and IEEE-754 exact std::sqrt.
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

double logGrainSpan();
TempStrengthRow tempStrengthAt(double kelvin);
double strainFactor(double rate);
double solveCappedDuctileViscosity(double rate, double inverseRate, double cap, double yield,
                                   double etaDiff, double etaDislRef, double etaQuartzRef,
                                   double dislStrainFactor, double quartzRoot4);

} // namespace derivean::rheology
