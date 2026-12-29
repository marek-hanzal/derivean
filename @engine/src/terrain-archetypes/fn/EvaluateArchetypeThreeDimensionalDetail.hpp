#pragma once

#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes {

// Evaluates Band A true 3D Dual Contouring signed-distance perturbation [m] (negative expands solid outward into
// overhangs/ledges/pillars; positive carves inward into crevasses/undercuts).
[[nodiscard]] double evaluateArchetypeThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double horizontalFilterWidthMeters) noexcept;

// Evaluates Band A true 3D outward-normal-gated surface matter attribution for an extracted vertex.
[[nodiscard]] ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters) noexcept;

// Evaluates outward-normal-gated surface matter directly from a cached Pass-1 ArchetypeCachedPointSample without
// re-evaluating the underlying macro geomorphology point field.
[[nodiscard]] ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatterFromCachedPoint(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, const ArchetypeCachedPointSample& cachedPoint) noexcept;

// Single-tap blended surface matter evaluator for multi-archetype CDLOD transition vertices using the already-computed
// heightfield elevation and normal (zero 3-tap finite-difference slopes) while reusing cached Pass-1 PointSample and
// prepared bolide crater lists when available.
[[nodiscard]] ArchetypeVolumeSample evaluateBlendedArchetypeSurfaceMatterFromHeightfield(
    const core::Vector3Double& queryWorldPositionMeters, double fineElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, const ArchetypeCachedPointSample* cachedPoint = nullptr,
    const PreparedBolideTileCraterList* preparedBolideCraters = nullptr) noexcept;

} // namespace derivean::engine::terrainArchetypes
