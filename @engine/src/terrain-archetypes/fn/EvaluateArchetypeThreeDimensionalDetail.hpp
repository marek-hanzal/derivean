#pragma once

#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes {

// Evaluates 2.5D outward-normal-gated surface matter attribution for Band B/C CDLOD and ColumnContextClipmap fallback.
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

// Single-tap blended surface matter evaluator for multi-archetype Band B/C heightfield vertices.
[[nodiscard]] ArchetypeVolumeSample evaluateBlendedArchetypeSurfaceMatterFromHeightfield(
    const core::Vector3Double& queryWorldPositionMeters, double fineElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, const ArchetypeCachedPointSample* cachedPoint = nullptr,
    const PreparedBolideTileCraterList* preparedBolideCraters = nullptr) noexcept;

} // namespace derivean::engine::terrainArchetypes
