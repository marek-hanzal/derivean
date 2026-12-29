#pragma once

#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes {

// Precomputes horizontal 2D land-archetype gates once per brick column so 19 Y-levels and edge normals avoid repeats.
[[nodiscard]] ArchetypeThreeDimensionalColumnCache prepareArchetypeThreeDimensionalColumnCache(
    const core::Vector3Double& surfaceDirectionUnit, double macroSurfaceElevationMeters,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, bool populateMatterParameters = false) noexcept;

// Fast cached signed-distance delta [m] matching evaluateArchetypeThreeDimensionalSignedDistanceDelta().
[[nodiscard]] double evaluateArchetypeThreeDimensionalSignedDistanceDeltaCached(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const ArchetypeThreeDimensionalColumnCache& columnCache) noexcept;

// Fast total chart-space signed-distance gradient (east, elevation, south) using exact analytical derivatives on
// OrogenicFoldBelt and column-cached 2D gates on all other regional land archetypes.
[[nodiscard]] core::Vector3Double evaluateArchetypeThreeDimensionalChartGradientCached(
    const core::Vector3Double& planetFixedSurfaceMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, double macroGradientEast, double macroGradientSouth, double cosineSlope,
    const core::Vector3Double& chartEastUnit, const core::Vector3Double& surfaceDirectionUnit,
    const core::Vector3Double& chartSouthUnit, double normalStepMeters,
    const ArchetypeThreeDimensionalColumnCache& columnCache) noexcept;

// Fast cached vertex surface-matter evaluation reusing precomputed macro point parameters when available.
[[nodiscard]] ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatterCached(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, const ArchetypeThreeDimensionalColumnCache* columnCache = nullptr) noexcept;

// Fast single-point macro elevation evaluator for exact 19x19 Band A coarse-brick corners (zero 3-tap finite slopes).
[[nodiscard]] ArchetypeLandCornerElevationSample evaluateArchetypeLandCornerElevationSample(
    const core::Vector3Double& surfaceDirectionUnit, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double clampedDetailBudget,
    double horizontalFilterWidthMeters) noexcept;

} // namespace derivean::engine::terrainArchetypes
