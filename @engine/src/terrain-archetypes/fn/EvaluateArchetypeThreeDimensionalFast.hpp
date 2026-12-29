#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Minimum horizontal filter width [m] at which the finest Nyquist-gated feature inside each land archetype begins
// attenuating; coarser target spacings <= this threshold evaluate bitwise-identical elevation to fine spacing.
[[nodiscard]] constexpr double archetypeMinimumNyquistFadeStartMeters(ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return 6.12;
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return 3.96;
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return 8.64;
    default:
        return 0.50;
    }
}

// Pre-gathers overlapping Worley craters across all 5 bolide impact tiers for a tile bounding sphere.
void prepareBolideTileCraterList(const core::Vector3Double& tileCenterUnit, double tileBoundingRadiusMeters,
                                 double planetRadiusMeters, double minimumFilterWidthMeters, std::uint64_t planetSeed,
                                 PreparedBolideTileCraterList& listOut) noexcept;

// Precomputes horizontal 2D land-archetype gates once per brick column so 19 Y-levels and edge normals avoid repeats.
[[nodiscard]] ArchetypeThreeDimensionalColumnCache prepareArchetypeThreeDimensionalColumnCache(
    const core::Vector3Double& surfaceDirectionUnit, double macroSurfaceElevationMeters,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, bool populateMatterParameters = false,
    const PreparedBolideTileCraterList* preparedBolideCraters = nullptr) noexcept;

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

// Fast single-point macro elevation evaluator for exact 19x19 Band A coarse-brick corners and CDLOD tiles (zero
// 3-tap finite slopes), optionally capturing the dominant archetype PointSample and using a pre-gathered bolide list.
[[nodiscard]] ArchetypeLandCornerElevationSample evaluateArchetypeLandCornerElevationSample(
    const core::Vector3Double& surfaceDirectionUnit, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double clampedDetailBudget, double horizontalFilterWidthMeters,
    ArchetypeCachedPointSample* cachedPointOut = nullptr,
    const PreparedBolideTileCraterList* preparedBolideCraters = nullptr,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr,
    bool applyBandBGeologicalProjection = true) noexcept;

} // namespace derivean::engine::terrainArchetypes
