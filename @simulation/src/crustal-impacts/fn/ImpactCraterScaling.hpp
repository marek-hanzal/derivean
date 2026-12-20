#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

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

// Simple-to-complex gravity transition diameter D_sc = 3.2 km * (9.81 / g) (Melosh 1989; Pike 1977).
[[nodiscard]] double computeSimpleToComplexTransitionDiameterMeters(
    double surfaceGravityMetersPerSecondSquared) noexcept;

[[nodiscard]] double computeCraterComplexityBlend(double craterDiameterMeters,
                                                  double surfaceGravityMetersPerSecondSquared) noexcept;

// Computes exact volume-conserving bowl depth, rim height, and central uplift for any diameter [40 m, 300 km]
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

// Evaluates unified broken power-law projectile differential flux d(N_dot)/dL [m^-1 s^-1] combining exact Brown et al.
// (2002) scaling (< 100 m) with Stuart & Binzel (2004) / Neukum, Ivanov & Hartmann (2001) km-scale scaling (> 100 m).
[[nodiscard]] double evaluateProjectileDifferentialFluxPerMeterPerSecond(double projectileDiameterMeters,
                                                                         double planetAgeSeconds,
                                                                         double planetRadiusMeters) noexcept;

// Integrates expected planetary impact count for any projectile band [minimumDiameter, maximumDiameter] over
// [beginSeconds, endSeconds] from the unified broken power-law population (exact integral of differential flux).
[[nodiscard]] double integrateExpectedProjectileImpactCount(double minimumProjectileDiameterMeters,
                                                            double maximumProjectileDiameterMeters, double beginSeconds,
                                                            double endSeconds, double planetRadiusMeters) noexcept;

// Integrates cumulative D >= 1 km crater fluence [km^-2] over [beginSeconds, endSeconds] from the unified population.
[[nodiscard]] double integrateBombardmentFluencePerSquareKilometer(double beginSeconds, double endSeconds) noexcept;

// Integrates expected planetary explicit macro impact count (L = 2.2..30 km) over [beginSeconds, endSeconds].
[[nodiscard]] double integrateExpectedMacroImpactCount(double beginSeconds, double endSeconds,
                                                       double planetRadiusMeters) noexcept;

// Deterministic SplitMix64 hash and unit-interval double conversion (100% platform- and thread-independent).
[[nodiscard]] std::uint64_t advanceDeterministicImpactHash(std::uint64_t value) noexcept;

[[nodiscard]] double hashToUnitOpenClosedDouble(std::uint64_t hashValue) noexcept;

// Samples diameter from exact inverse CDF of dN/dD proportional to D^-alpha on [minimumDiameter, maximumDiameter].
[[nodiscard]] double samplePowerLawCraterDiameterMeters(double uniformUnitSample, double minimumDiameterMeters,
                                                        double maximumDiameterMeters,
                                                        double differentialExponent) noexcept;

// Samples projectile diameter from exact inverse CDF of the unified broken power-law population on
// [minimumDiameterMeters, maximumDiameterMeters] (handles intervals below, above, or straddling the 100 m break).
[[nodiscard]] double sampleUnifiedProjectileDiameterMeters(double uniformUnitSample, double minimumDiameterMeters,
                                                           double maximumDiameterMeters) noexcept;

} // namespace derivean::simulation::crustalImpacts
