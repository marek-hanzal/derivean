#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Shared subtle bedding-plane undulation so Band A 3D ferruginous cornices and Band A/B/C horizontal sandstone strata
// align cleanly on the exact same vertical sedimentary horizons across every pillar shaft.
[[nodiscard]] inline double evaluateJointedAreniteBeddingOffsetMeters(
    const core::Vector3Double& queryWorldPositionMeters, std::uint64_t planetSeed) noexcept {
    return 1.6 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 380.0, planetSeed ^ 0x41524542454431ULL);
}

// Evaluates uniform horizontal ferruginous ironstone cornice wave in [-0.90, +0.90] meters along the entire vertical
// pillar shaft (from base to summit!): positive values are hard iron-cemented protruding ledges every ~11.5 m; negative
// values are recessed softer cross-bedded sandstone alcoves casting crisp horizontal shadows.
// Analytical vertical derivative strictly bounded:
//   0.58*(2*pi/11.5) + 0.28*(2*pi/23.0) = 0.3169 + 0.0765 = 0.3934 <= 0.40 (QEF-safe Dual Contouring!).
[[nodiscard]] inline double evaluateJointedAreniteIronstoneStrataWave(
    double heightAboveChasmFloorMeters, const core::Vector3Double& queryWorldPositionMeters,
    std::uint64_t planetSeed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double beddingCoordinateMeters =
        heightAboveChasmFloorMeters + evaluateJointedAreniteBeddingOffsetMeters(queryWorldPositionMeters, planetSeed);
    const double primaryIronstoneBand = std::sin(twoPi * (beddingCoordinateMeters / 11.5));
    const double majorBenchBand = std::sin(twoPi * (beddingCoordinateMeters / 23.0) + 0.85);
    return 0.58 * primaryIronstoneBand + 0.28 * majorBenchBand;
}

// True 3D Band A Dual Contouring overhanging ferruginous sandstone cornices (< 0 outward projection) and recessed
// cross-bedded sandstone alcoves (> 0 inward recess) on steep vertical pillar shafts.
// Strictly Nyquist-gated to Band A (< 6 m filter width), |delta| <= 2.1 m, |d(delta)/dy| <= 0.40.
[[nodiscard]] inline double evaluateJointedAreniteThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double nyquistBandAGate = evaluateWavelengthNyquistWeight(26.0, safeFilterWidthMeters);
    if (!(nyquistBandAGate > 1.0e-4)) {
        return 0.0;
    }
    const double surfaceWindow =
        1.0 - evaluateHermiteSmoothStep(5.5, 15.0, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
    if (!(surfaceWindow > 1.0e-4)) {
        return 0.0;
    }

    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
            ? queryWorldPositionMeters
            : worldContext.unitDirection);
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4152454E49544531ULL);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4152454E49544532ULL);
    const JointedArenitePointSample pointSample =
        evaluateJointedArenitePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double chasmFloorElevationMeters = baseElevationMeters + pointSample.chasmFloorElevationOffsetMeters;
    const double macroHeightAboveFloorMeters = macroSurfaceElevationMeters - chasmFloorElevationMeters;
    const double floorProtectionGate = evaluateHermiteSmoothStep(9.0, 18.0, macroHeightAboveFloorMeters);
    const double shaftZoneGate = floorProtectionGate * (1.0 - 0.90 * pointSample.pillarSummitMask);
    if (!(shaftZoneGate > 1.0e-4)) {
        return 0.0;
    }

    const double queryHeightAboveFloorMeters = queryElevationMeters - chasmFloorElevationMeters;
    const double strataWaveMeters = evaluateJointedAreniteIronstoneStrataWave(
        queryHeightAboveFloorMeters, queryWorldPositionMeters, worldContext.planetSeed);
    const double verticalFractureModulation =
        0.86 + 0.14 * evaluateSmoothLatticeNoiseSigned(core::Vector3Double{queryWorldPositionMeters.coordinateX,
                                                                           queryWorldPositionMeters.coordinateY * 0.16,
                                                                           queryWorldPositionMeters.coordinateZ},
                                                       18.0, worldContext.planetSeed ^ 0x41524652414331ULL);

    const double rawSignedDeltaMeters = -1.0 * strataWaveMeters * verticalFractureModulation;
    return std::clamp(rawSignedDeltaMeters, -2.1, 2.1) * nyquistBandAGate * surfaceWindow * shaftZoneGate;
}

} // namespace derivean::engine::terrainArchetypes::detail
