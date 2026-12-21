#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/ObliqueEjectaHarmonicCoefficients.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Pre-computed crater tangent frame, elliptical axes, reciprocal scales, and cached aftermath/burial constants
// hoisted once per crater in ImpactCraterSpatialIndex and RegionalImpactCraterSet.
struct PreparedObliqueCraterGeometry {
    core::Vector3Double centerDirection{0.0, 1.0, 0.0};
    core::Vector3Double downrangeAxis{1.0, 0.0, 0.0};
    core::Vector3Double crossrangeAxis{0.0, 0.0, 1.0};
    double rimRadiusMeters = 0.0;
    double inverseRimRadiusMeters = 0.0;
    double semiMajorAxisMeters = 0.0;
    double semiMinorAxisMeters = 0.0;
    double inverseSemiMajorAxisMeters = 0.0;
    double inverseSemiMinorAxisMeters = 0.0;
    double outerMultiple = simpleEjectaOuterRadiusMultiple;
    double outerBoundingRadiusMeters = 0.0;
    double warpOuterLimit = 0.0;
    double inverseWarpOuterSpan = 0.0;
    double inverseEjectaSpan = 0.0;
    double maximumBoulderDiameterMeters = 0.0;
    double freshness = 0.0;
    double effectiveExcavationMeters = 0.0;
    double effectiveRimMeters = 0.0;
    double effectiveUpliftMeters = 0.0;
    double complexityBlend = 0.0;
    double peakRingBlend = 0.0;
    double burialFillMeters = 0.0;
    double totalReliefMeters = 0.0;
    double burialExposure = 0.0;
    double topCapFade = 0.0;
    double reliefExposure = 0.0;
    double opticalFreshness = 0.0;
    std::uint64_t craterAftermathSeed = 0U;
    std::uint64_t secondaryAftermathSeed = 0U;
    std::uint64_t tertiaryAftermathSeed = 0U;
    std::uint64_t preparedMorphologySeed = 0U;
    double preparedGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
    float preparedExcavationDepthMeters = 0.0F;
    float preparedRimHeightMeters = 0.0F;
    float preparedCentralUpliftHeightMeters = 0.0F;
    float preparedBurialFillMeters = 0.0F;
    float preparedDegradationFraction = 0.0F;
    float preparedComplexityBlend = 0.0F;
    ObliqueEjectaHarmonicCoefficients harmonics{};
    bool isOblique = false;
    bool isElliptical = false;
    bool hasPrecomputedAftermath = false;
};

} // namespace derivean::simulation::crustalImpacts
