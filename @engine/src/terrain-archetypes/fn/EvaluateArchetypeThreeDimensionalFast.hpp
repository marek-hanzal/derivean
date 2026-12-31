#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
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

struct ArchetypeLandCornerElevationSample {
    double solidBedElevationMeters = 0.0;
    float threeDimensionalDetailAmplitudeMeters = 0.0f;
    bool valid = false;
};

// Fast single-point macro 2.5D elevation evaluator for sculpted fallback collision and ColumnContextClipmap CPU
// sampling. True 3D VolumeStack SDF evaluation lives exclusively in Slang compute shaders (@render/shader/sparse-sdf/).
[[nodiscard]] ArchetypeLandCornerElevationSample evaluateArchetypeLandCornerElevationSample(
    const core::Vector3Double& surfaceDirectionUnit, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double clampedDetailBudget, double horizontalFilterWidthMeters,
    ArchetypeCachedPointSample* cachedPointOut = nullptr,
    const PreparedBolideTileCraterList* preparedBolideCraters = nullptr,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr,
    bool applyBandBGeologicalProjection = false,
    const multiscaleField::MultiscaleFieldContext* multiscaleContext = nullptr) noexcept;

} // namespace derivean::engine::terrainArchetypes
