#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "terrain-tile-manager/fn/PackCdlodHeightfieldVertex.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] inline core::Vector3Double sampleCdlodChartUnitDirection(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters, double eastMeters,
    double southMeters) noexcept {
    const glm::dvec3 direction = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
    return {direction.x, direction.y, direction.z};
}

inline void prepareCdlodTileBolideCraterList(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters, double originEastMeters,
    double originSouthMeters, double edgeMeters, double haloPaddingMeters, double minimumFilterWidthMeters,
    std::uint64_t planetSeed, engine::terrainArchetypes::PreparedBolideTileCraterList& listOut) noexcept {
    const core::Vector3Double centerUnit = sampleCdlodChartUnitDirection(
        explorer, planetRadiusMeters, originEastMeters + 0.5 * edgeMeters, originSouthMeters + 0.5 * edgeMeters);
    const std::array<core::Vector3Double, 4U> outerCorners{
        sampleCdlodChartUnitDirection(explorer, planetRadiusMeters, originEastMeters - haloPaddingMeters,
                                      originSouthMeters - haloPaddingMeters),
        sampleCdlodChartUnitDirection(explorer, planetRadiusMeters, originEastMeters + edgeMeters + haloPaddingMeters,
                                      originSouthMeters - haloPaddingMeters),
        sampleCdlodChartUnitDirection(explorer, planetRadiusMeters, originEastMeters - haloPaddingMeters,
                                      originSouthMeters + edgeMeters + haloPaddingMeters),
        sampleCdlodChartUnitDirection(explorer, planetRadiusMeters, originEastMeters + edgeMeters + haloPaddingMeters,
                                      originSouthMeters + edgeMeters + haloPaddingMeters),
    };
    double maximumChordMeters = 0.0;
    for (const auto& cornerUnit : outerCorners) {
        maximumChordMeters =
            std::max(maximumChordMeters,
                     planetRadiusMeters * core::computeVectorLength(core::subtractVectors(cornerUnit, centerUnit)));
    }
    engine::terrainArchetypes::prepareBolideTileCraterList(
        centerUnit, maximumChordMeters * 1.02 + 2.0, planetRadiusMeters, minimumFilterWidthMeters, planetSeed, listOut);
}

[[nodiscard]] inline double evaluateFastCdlodNodeElevationMeters(
    const engine::terrainArchetypes::WorldArchetypeContext& context,
    const engine::terrainArchetypes::RegionalArchetypeWeights& weights, double filterWidthMeters,
    bool& isSculptedLandOut, engine::terrainArchetypes::ArchetypeCachedPointSample* cachedPointOut = nullptr,
    const engine::terrainArchetypes::PreparedBolideTileCraterList* preparedBolideCraters = nullptr,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) noexcept {
    using namespace engine::terrainArchetypes;
    if (cachedPointOut != nullptr) {
        cachedPointOut->valid = false;
        cachedPointOut->cachedIdentifier = ArchetypeIdentifier::Fallback;
        cachedPointOut->hasGeologicalFieldSample = false;
        cachedPointOut->geologicalStackWeight = 0.0f;
    }
    const ArchetypeIdentifier primary = weights.primaryIdentifier;
    isSculptedLandOut =
        (!weights.isFallback && isCdlodSculptedLandArchetype(primary)) || context.hasGeologicalStackRecipeOverride;
    if ((weights.isFallback || primary == ArchetypeIdentifier::Fallback) && !context.hasGeologicalStackRecipeOverride) {
        return context.solidSeabedElevationMeters;
    }
    if (!context.hasGeologicalStackRecipeOverride && primary == ArchetypeIdentifier::LiquidWaterOcean) {
        return context.hasWater ? engine::surfaceVolumetricTerrain::clampVolumetricSubmergedBedElevationMeters(
                                      context.solidSeabedElevationMeters, context.waterSurfaceReferenceElevationMeters)
                                : context.solidSeabedElevationMeters;
    }
    if (!context.hasGeologicalStackRecipeOverride && primary == ArchetypeIdentifier::MoltenSilicateOcean &&
        filterWidthMeters >= moltenCrustReliefFilterFadeEndMeters) {
        return context.solidSeabedElevationMeters;
    }
    const ArchetypeLandCornerElevationSample sample =
        evaluateArchetypeLandCornerElevationSample(context.unitDirection, context, weights, 1.0, filterWidthMeters,
                                                   cachedPointOut, preparedBolideCraters, stratigraphyState);
    return sample.valid ? sample.solidBedElevationMeters : context.solidSeabedElevationMeters;
}

[[nodiscard]] inline glm::vec3 computeCdlodCentralDifferenceNormal(double westElevation, double eastElevation,
                                                                   double northElevation, double southElevation,
                                                                   double doubleSpacingMeters) noexcept {
    const double gradientEast = (eastElevation - westElevation) / doubleSpacingMeters;
    const double gradientSouth = (southElevation - northElevation) / doubleSpacingMeters;
    return glm::normalize(glm::vec3{static_cast<float>(-gradientEast), 1.0f, static_cast<float>(-gradientSouth)});
}

inline void computeCdlodCoarseEvenNormals(const std::vector<double>& coarseHaloElevations, double coarseSpacingMeters,
                                          std::vector<glm::vec3>& coarseEvenNormalsOut) noexcept {
    const double doubleCoarseSpacingMeters = 2.0 * coarseSpacingMeters;
    for (std::uint32_t southEven = 0U; southEven < cdlodCoarseEvenSide; ++southEven) {
        for (std::uint32_t eastEven = 0U; eastEven < cdlodCoarseEvenSide; ++eastEven) {
            const std::size_t center = static_cast<std::size_t>(southEven + 1U) * cdlodCoarseHaloSide + (eastEven + 1U);
            coarseEvenNormalsOut[static_cast<std::size_t>(southEven) * cdlodCoarseEvenSide + eastEven] =
                computeCdlodCentralDifferenceNormal(
                    coarseHaloElevations[center - 1U], coarseHaloElevations[center + 1U],
                    coarseHaloElevations[center - cdlodCoarseHaloSide],
                    coarseHaloElevations[center + cdlodCoarseHaloSide], doubleCoarseSpacingMeters);
        }
    }
}

} // namespace derivean::render::terrainTileManager::detail
