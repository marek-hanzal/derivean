#pragma once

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
[[nodiscard]] double computeCraterSignedVolumeCubicMeters(const ImpactCraterRecord& crater) noexcept;

// Integrates Neukum, Ivanov & Hartmann (2001) + Marchi et al. (2014) chronology flux over [beginSeconds, endSeconds].
[[nodiscard]] double integrateBombardmentFluencePerSquareKilometer(double beginSeconds, double endSeconds) noexcept;

// Integrates expected planetary macro impact count (D = 4..300 km) over [beginSeconds, endSeconds] scaled by surface
// area.
[[nodiscard]] double integrateExpectedMacroImpactCount(double beginSeconds, double endSeconds,
                                                       double planetRadiusMeters) noexcept;

// Deterministic SplitMix64 hash and unit-interval double conversion (100% platform- and thread-independent).
[[nodiscard]] std::uint64_t advanceDeterministicImpactHash(std::uint64_t value) noexcept;

[[nodiscard]] double hashToUnitOpenClosedDouble(std::uint64_t hashValue) noexcept;

// Samples diameter from exact inverse CDF of dN/dD proportional to D^-alpha on [minimumDiameter, maximumDiameter].
[[nodiscard]] double samplePowerLawCraterDiameterMeters(double uniformUnitSample, double minimumDiameterMeters,
                                                        double maximumDiameterMeters,
                                                        double differentialExponent) noexcept;

} // namespace derivean::simulation::crustalImpacts
