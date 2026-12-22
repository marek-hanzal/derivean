#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

struct VolumeConservingCraterDimensions {
    double rimRadiusMeters = 0.0;
    double excavationDepthMeters = 0.0;
    double rimHeightMeters = 0.0;
    double centralUpliftHeightMeters = 0.0;
    double complexityBlend = 0.0;
    double outerRadiusMultiple = 3.5;
};

struct PiGroupCraterDiameterScaling {
    double transientCraterDiameterMeters = 0.0;
    double rawFinalRimDiameterMeters = 0.0;
    double complexityBlend = 0.0;
};

// Simple-to-complex gravity transition diameter D_sc = 3.2 km * (9.81 / g) (Melosh 1989; Pike 1977).
[[nodiscard]] inline double computeSimpleToComplexTransitionDiameterMeters(
    double surfaceGravityMetersPerSecondSquared) noexcept {
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    return simpleToComplexReferenceDiameterMeters * (earthReferenceSurfaceGravityMetersPerSecondSquared / safeGravity);
}

[[nodiscard]] inline double computeCraterComplexityBlend(double craterDiameterMeters,
                                                         double surfaceGravityMetersPerSecondSquared) noexcept {
    const double transitionDiameter =
        computeSimpleToComplexTransitionDiameterMeters(surfaceGravityMetersPerSecondSquared);
    const double safeDiameter = std::max(craterDiameterMeters, 1.0);
    // log2(safeDiameter / transitionDiameter) <= -0.5 iff safeDiameter^2 <= 0.5 * transitionDiameter^2.
    if (safeDiameter * safeDiameter <= 0.5 * transitionDiameter * transitionDiameter) {
        return 0.0;
    }
    const double logRatio = std::log2(safeDiameter / transitionDiameter);
    return evaluateCubicSmoothstep(-0.5, 1.0, logRatio);
}

// Reconciled Holsapple (1993) Table 1 competent-rock & Collins, Melosh & Marcus (2005) Eqs. 21, 22 & 27 Pi-group
// transient and smooth simple-to-complex final rim crater diameter scaling (radius-based pi_2 = g * a / v^2 paired
// with Table 1 hard-rock K_2 = 1.0).
[[nodiscard]] inline PiGroupCraterDiameterScaling computePiGroupCraterDiameterScaling(
    double projectileDiameterMeters, double projectileDensityKilogramsPerCubicMeter,
    double targetDensityKilogramsPerCubicMeter, double surfaceGravityMetersPerSecondSquared,
    double impactSpeedMetersPerSecond, double sineImpactAngle, double effectiveTargetStrengthPascals) noexcept {
    if (!(projectileDiameterMeters > 0.0) || !(projectileDensityKilogramsPerCubicMeter > 0.0) ||
        !(targetDensityKilogramsPerCubicMeter > 0.0) || !(impactSpeedMetersPerSecond > 0.0)) {
        return {};
    }
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double speedSquared = impactSpeedMetersPerSecond * impactSpeedMetersPerSecond;
    const double clampedTargetStrengthPascals = std::max(effectiveTargetStrengthPascals, 1.0e5);
    const double projectileRadiusMeters = 0.5 * projectileDiameterMeters;
    const double gravityParameterPi2 = (safeGravity * projectileRadiusMeters) / speedSquared;
    const double strengthParameterPi3 =
        clampedTargetStrengthPascals / (targetDensityKilogramsPerCubicMeter * speedSquared);
    const double strengthExponent = 0.5 * (2.0 + piGroupCouplingExponentMu);
    const double combinedPiParameter =
        gravityParameterPi2 + piGroupStrengthCouplingCoefficient * std::pow(strengthParameterPi3, strengthExponent);
    const double densityFactor =
        std::cbrt(projectileDensityKilogramsPerCubicMeter / targetDensityKilogramsPerCubicMeter);
    const double angleFactor = std::cbrt(std::clamp(sineImpactAngle, 1.0e-3, 1.0));
    const double transientCraterDiameterMeters =
        piGroupTransientDiameterCoefficient * projectileDiameterMeters * densityFactor * angleFactor *
        std::pow(std::max(combinedPiParameter, 1.0e-18), -piGroupGravityExponentBeta);
    const double transitionDiameterMeters = computeSimpleToComplexTransitionDiameterMeters(safeGravity);
    const double simpleFinalDiameterMeters = simpleRimToTransientDiameterRatio * transientCraterDiameterMeters;
    const double complexFinalDiameterMeters =
        complexRimToTransientDiameterCoefficient * transientCraterDiameterMeters *
        std::pow(std::max(transientCraterDiameterMeters / transitionDiameterMeters, 1.0),
                 complexRimTransientDiameterExponent - 1.0);
    const double complexityBlend = computeCraterComplexityBlend(simpleFinalDiameterMeters, safeGravity);
    const double rawFinalRimDiameterMeters =
        (1.0 - complexityBlend) * simpleFinalDiameterMeters +
        complexityBlend * std::max(complexFinalDiameterMeters, simpleFinalDiameterMeters);
    return PiGroupCraterDiameterScaling{
        .transientCraterDiameterMeters = transientCraterDiameterMeters,
        .rawFinalRimDiameterMeters = rawFinalRimDiameterMeters,
        .complexityBlend = complexityBlend,
    };
}

// Computes exact volume-conserving bowl depth, rim height, and central uplift for any diameter [40 m, 0.45 * R_planet]
// and gravity using high-order Gauss-Legendre radial integration (relative volume residual < 1e-11).
[[nodiscard]] VolumeConservingCraterDimensions computeVolumeConservingCraterDimensions(
    double craterDiameterMeters, double surfaceGravityMetersPerSecondSquared) noexcept;

// Computes dimensionless signed volume integral 2*pi*R^2 * integral(u * deltaH(u) du) for direct verification.
[[nodiscard]] double computeCraterSignedVolumeCubicMeters(
    const ImpactCraterRecord& crater,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept;

// Computes positive rim + continuous ejecta volume integral (equal to excavated bowl volume for fresh craters).
[[nodiscard]] double computeCraterPositiveRimVolumeCubicMeters(
    const ImpactCraterRecord& crater,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept;

// Unified Neukum, Ivanov & Hartmann (2001) bombardment chronology Phi(t) = 1 + c * exp(-t / tau) anchored to modern
// Earth (Phi -> 1 as t -> infinity).
[[nodiscard]] double computeBombardmentChronologyFactor(double planetAgeSeconds) noexcept;

// Integrates Phi(t) over [beginSeconds, endSeconds] in effective modern-Earth equivalent seconds.
[[nodiscard]] double integrateBombardmentChronologySeconds(double beginSeconds, double endSeconds) noexcept;

// Dimensionless cumulative factor N_modern(>L) / C_0 continuous across the 100 m break diameter:
// exact L^-2.70 for L <= 100 m (Brown et al. 2002), transitioning to L_b^-2.70 * (L / L_b)^-2.08 for L > 100 m
// (Stuart & Binzel 2004; Neukum, Ivanov & Hartmann 2001).
[[nodiscard]] inline double evaluateModernEarthNormalizedCumulativeRate(double projectileDiameterMeters) noexcept {
    if (projectileDiameterMeters <= bolideSizeFrequencyBreakDiameterMeters) {
        return std::pow(projectileDiameterMeters, -bolideDiameterCumulativeSlope);
    }
    const double breakCumulative = std::pow(bolideSizeFrequencyBreakDiameterMeters, -bolideDiameterCumulativeSlope);
    return breakCumulative * std::pow(projectileDiameterMeters / bolideSizeFrequencyBreakDiameterMeters,
                                      -largeBolideDiameterCumulativeSlope);
}

// Safronov (1969) gravitational focusing factor relative to modern Earth's Neukum/Brown flux reference:
//   (1 + v_esc^2 / v_infinity^2) / (1 + v_esc,Earth^2 / v_infinity^2)
// Equals exact 1.0 at Earth reference escape velocity (11,186 m/s) while scaling Moon, Mars, and Super-Earth fluxes.
[[nodiscard]] inline double computeGravitationalFocusingFactorRelativeToEarth(
    double escapeVelocityMetersPerSecond) noexcept {
    if (!std::isfinite(escapeVelocityMetersPerSecond)) {
        return 1.0;
    }
    const double safeEscapeSpeed = std::max(escapeVelocityMetersPerSecond, 0.0);
    constexpr double approachSpeedSquared =
        referenceBolideApproachSpeedMetersPerSecond * referenceBolideApproachSpeedMetersPerSecond;
    constexpr double earthFocusingDenominator =
        1.0 + (earthReferenceEscapeVelocityMetersPerSecond * earthReferenceEscapeVelocityMetersPerSecond) /
                  approachSpeedSquared;
    const double planetFocusingNumerator = 1.0 + (safeEscapeSpeed * safeEscapeSpeed) / approachSpeedSquared;
    return planetFocusingNumerator / earthFocusingDenominator;
}

// Evaluates unified broken power-law projectile differential flux d(N_dot)/dL [m^-1 s^-1] combining exact Brown et al.
// (2002) scaling (< 100 m) with Stuart & Binzel (2004) / Neukum, Ivanov & Hartmann (2001) km-scale scaling (> 100 m),
// scaled by planetary surface area and Safronov gravitational focusing relative to Earth.
[[nodiscard]] double evaluateProjectileDifferentialFluxPerMeterPerSecond(
    double projectileDiameterMeters, double planetAgeSeconds, double planetRadiusMeters,
    double escapeVelocityMetersPerSecond = earthReferenceEscapeVelocityMetersPerSecond) noexcept;

// Integrates expected planetary impact count for any projectile band [minimumDiameter, maximumDiameter] over
// [beginSeconds, endSeconds] from the unified broken power-law population (exact integral of differential flux).
[[nodiscard]] double integrateExpectedProjectileImpactCount(
    double minimumProjectileDiameterMeters, double maximumProjectileDiameterMeters, double beginSeconds,
    double endSeconds, double planetRadiusMeters,
    double escapeVelocityMetersPerSecond = earthReferenceEscapeVelocityMetersPerSecond) noexcept;

// Integrates cumulative D >= 1 km crater fluence [km^-2] over [beginSeconds, endSeconds] from the unified population,
// scaled by Safronov gravitational focusing relative to Earth.
[[nodiscard]] double integrateBombardmentFluencePerSquareKilometer(
    double beginSeconds, double endSeconds,
    double escapeVelocityMetersPerSecond = earthReferenceEscapeVelocityMetersPerSecond) noexcept;

// Integrates expected planetary explicit macro impact count (L = 2.2..30 km) over [beginSeconds, endSeconds].
[[nodiscard]] double integrateExpectedMacroImpactCount(
    double beginSeconds, double endSeconds, double planetRadiusMeters,
    double escapeVelocityMetersPerSecond = earthReferenceEscapeVelocityMetersPerSecond) noexcept;

// Deterministic SplitMix64 hash and unit-interval double conversion (100% platform- and thread-independent).
[[nodiscard]] inline std::uint64_t advanceDeterministicImpactHash(std::uint64_t value) noexcept {
    std::uint64_t state = value + 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline double hashToUnitOpenClosedDouble(std::uint64_t hashValue) noexcept {
    constexpr double inverseScale = 1.0 / static_cast<double>(1ULL << 53U);
    return (static_cast<double>(hashValue >> 11U) + 0.5) * inverseScale;
}

// Samples diameter from exact inverse CDF of dN/dD proportional to D^-alpha on [minimumDiameter, maximumDiameter].
[[nodiscard]] double samplePowerLawCraterDiameterMeters(double uniformUnitSample, double minimumDiameterMeters,
                                                        double maximumDiameterMeters,
                                                        double differentialExponent) noexcept;

// Samples projectile diameter from exact inverse CDF of the unified broken power-law population on
// [minimumDiameterMeters, maximumDiameterMeters] (handles intervals below, above, or straddling the 100 m break).
[[nodiscard]] double sampleUnifiedProjectileDiameterMeters(double uniformUnitSample, double minimumDiameterMeters,
                                                           double maximumDiameterMeters) noexcept;

} // namespace derivean::simulation::crustalImpacts
