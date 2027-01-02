#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "planet-columns/schema/PlanetColumns.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalLocalFeatureChannels.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr int tileWidthCells = detail::surfaceCollisionTileWidth;
constexpr int verticesPerSide = detail::surfaceCollisionTileVerticesPerSide;
constexpr double inverseCellsPerMeter = 1.0 / static_cast<double>(surfaceCellsPerMeter);

[[nodiscard]] glm::dvec3 computeCollisionCornerDirection(const SurfaceExplorer& explorer, double radiusMeters,
                                                         glm::ivec2 cornerCell) noexcept {
    const glm::dvec2 slope = (glm::dvec2(cornerCell) * inverseCellsPerMeter) / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

} // namespace

namespace detail {

DynamicCollisionOverlayOverlap detectDynamicCollisionOverlayOverlap(const SurfaceRelief& relief,
                                                                    const SurfaceExplorer& explorer,
                                                                    double radiusMeters, glm::dvec2 minimumChartMeters,
                                                                    glm::dvec2 maximumChartMeters) noexcept {
    return DynamicCollisionOverlayOverlap{
        .touchesLocalFlow = relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
                            chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                                               minimumChartMeters, maximumChartMeters),
        .touchesLiveBolideCraters =
            relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
            surfaceBolides::chartBoundsOverlapLiveBolideCraters(*relief.liveBolideCraters, explorer, radiusMeters,
                                                                minimumChartMeters, maximumChartMeters),
        .touchesLiveSeismicEdits =
            relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) &&
            seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*relief.liveSeismicEdits, explorer, radiusMeters,
                                                                 minimumChartMeters, maximumChartMeters),
    };
}

double sampleSurfaceCollisionCornerElevationMeters(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::ivec2 cornerCell, bool touchesDynamicOverlay, std::uint32_t& triangleHintInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const SingleDelaunayTriangleRegion* singleTriangle,
    terrainArchetypes::DirectColumnTriangleCache* triangleCache) noexcept {
    const glm::dvec3 direction = computeCollisionCornerDirection(explorer, radiusMeters, cornerCell);
    if (isPlanetarySurfaceTerrainEligible(&relief)) {
        using namespace terrainArchetypes;
        const core::Vector3Double unitDirection{direction.x, direction.y, direction.z};
        const LiveArchetypeEvents liveEvents{};
        const WorldArchetypeContext context = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            planetary, unitDirection, radiusMeters, triangleHintInOut, singleTriangle, regionalImpactCraters, &relief,
            liveEvents, triangleCache);
        constexpr ArchetypeDebugSettings solidSettings{};
        const multiscaleField::MultiscaleFieldContext multiscaleContext =
            evaluateWorldArchetypeMultiscaleField(context);
        const RegionalArchetypeWeights weights =
            evaluateRegionalArchetype(context, multiscaleContext, solidSettings, false);
        if (!weights.isFallback || context.hasGeologicalStackRecipeOverride) {
            const auto* stratigraphyState =
                planetary.processFields.sourceColumns ? &planetary.processFields.sourceColumns->stratigraphy : nullptr;
            const ArchetypeLandCornerElevationSample elevationSample = evaluateArchetypeLandCornerElevationSample(
                context.unitDirection, context, weights, 1.0, canonicalSurfaceBaseElevationFilterWidthMeters, nullptr,
                nullptr, stratigraphyState, false, &multiscaleContext);
            if (elevationSample.valid && std::isfinite(elevationSample.solidBedElevationMeters)) {
                double elevationMeters = elevationSample.solidBedElevationMeters;
                if (relief.liveMesoElevation != nullptr && !context.hasLiveDepositedMaterialOverride) {
                    double liveMesoDeltaMeters = 0.0;
                    if (relief.liveMesoElevation->sampleElevationDeltaAtDirectionMeters(direction,
                                                                                        liveMesoDeltaMeters) &&
                        std::isfinite(liveMesoDeltaMeters)) {
                        elevationMeters += liveMesoDeltaMeters;
                    }
                }
                if (context.hasWater && context.waterDepthMeters > 0.0 &&
                    std::isfinite(context.waterSurfaceReferenceElevationMeters)) {
                    const double waterOrIceElevationMeters =
                        context.surfaceIceFraction >= surfaceConsolidatedSeaIceThreshold
                            ? (context.waterSurfaceReferenceElevationMeters +
                               std::max(0.0, context.seaIceFreeboardDeltaMeters))
                            : context.waterSurfaceReferenceElevationMeters;
                    elevationMeters = std::max(elevationMeters, waterOrIceElevationMeters);
                }
                const float moltenWeight =
                    weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)];
                if (weights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean || moltenWeight > 0.25f) {
                    const LocalFeatureArchetypeResult moltenResult =
                        terrainArchetypes::detail::evaluateMoltenSilicateArchetype(
                            context.worldPositionMeters, context.elevationMeters, context, inverseCellsPerMeter);
                    if (moltenResult.fluid.hasFluid && std::isfinite(moltenResult.fluid.fluidSurfaceElevationMeters)) {
                        elevationMeters = std::max(elevationMeters, moltenResult.fluid.fluidSurfaceElevationMeters);
                    }
                }
                return elevationMeters;
            }
        }
    }

    double elevationMeters = 0.0;
    if (touchesDynamicOverlay) {
        static_cast<void>(sampleSurfaceReliefWithHint(relief, direction, triangleHintInOut, &elevationMeters, nullptr,
                                                      regionalImpactCraters, true, singleTriangle));
    } else {
        static_cast<void>(samplePlanetarySurfaceWithHint(planetary, direction, triangleHintInOut, &elevationMeters,
                                                         nullptr, regionalImpactCraters, true, singleTriangle));
    }
    if (relief.liveMesoElevation != nullptr) {
        double liveMesoDeltaMeters = 0.0;
        if (relief.liveMesoElevation->sampleElevationDeltaAtDirectionMeters(direction, liveMesoDeltaMeters) &&
            std::isfinite(liveMesoDeltaMeters)) {
            elevationMeters += liveMesoDeltaMeters;
        }
    }
    return elevationMeters;
}

} // namespace detail

SurfaceCollisionTile readSurfaceCollisionTile(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 minimumCell,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle) {
    if (relief == nullptr) {
        return 0.0f;
    }
    const glm::dvec2 tileMinimumMeters = glm::dvec2(minimumCell) * inverseCellsPerMeter;
    const glm::dvec2 tileMaximumMeters =
        glm::dvec2(minimumCell + glm::ivec2{tileWidthCells, tileWidthCells}) * inverseCellsPerMeter;
    const detail::DynamicCollisionOverlayOverlap overlap = detail::detectDynamicCollisionOverlayOverlap(
        *relief, explorer, radiusMeters, tileMinimumMeters, tileMaximumMeters);

    detail::SurfaceCollisionTileElevations elevations{};
    double minimumElevationMeters = std::numeric_limits<double>::infinity();
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();

    if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        if (!overlap.touchesLocalFlow && !overlap.touchesLiveBolideCraters && !overlap.touchesLiveSeismicEdits) {
            return static_cast<float>(surfaceVoxelColumnElevationMeters(relief->reference));
        }
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        for (int southOffset = 0; southOffset < verticesPerSide; ++southOffset) {
            for (int eastOffset = 0; eastOffset < verticesPerSide; ++eastOffset) {
                const glm::dvec3 direction = computeCollisionCornerDirection(
                    explorer, radiusMeters, minimumCell + glm::ivec2{eastOffset, southOffset});
                double elevationMeters = 0.0;
                static_cast<void>(sampleSurfaceReliefWithHint(*relief, direction, triangleHint, &elevationMeters,
                                                              nullptr, nullptr, true));
                minimumElevationMeters = std::min(minimumElevationMeters, elevationMeters);
                maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
                elevations[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)] =
                    static_cast<float>(elevationMeters);
            }
        }
        return detail::finalizeSurfaceCollisionTile(elevations, minimumElevationMeters, maximumElevationMeters);
    }

    const auto& planetary = *relief->planetaryCells;
    // Keep Jolt collision 1:1 with rendered basalt magma-ocean crust relief even outside the 256 m local flow patch.
    const bool tileTouchesDynamicOverlay = overlap.touchesLocalFlow || planetary.hasAuthoritativeMoltenSurface ||
                                           overlap.touchesLiveBolideCraters || overlap.touchesLiveSeismicEdits;

    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters = nullptr;
    const SingleDelaunayTriangleRegion* activeSingleTriangle =
        (sharedSingleTriangle != nullptr && sharedSingleTriangle->valid) ? sharedSingleTriangle : nullptr;
    SingleDelaunayTriangleRegion localSingleTriangle{};
    if (sharedRegionalCraters != nullptr && sharedRegionalCraters->valid) {
        activeRegionalCraters = sharedRegionalCraters;
    } else {
        auto& regionalImpactCraters = acquireThreadLocalRegionalImpactCraterSet();
        prepareChartRegionImpactCraters(planetary, explorer, radiusMeters, tileMinimumMeters, tileMaximumMeters,
                                        regionalImpactCraters, &triangleHint,
                                        activeSingleTriangle == nullptr ? &localSingleTriangle : nullptr);
        activeRegionalCraters = regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
        if (activeSingleTriangle == nullptr && localSingleTriangle.valid) {
            activeSingleTriangle = &localSingleTriangle;
        }
    }

    terrainArchetypes::DirectColumnTriangleCache tileTriangleCache{};
    for (int southOffset = 0; southOffset < verticesPerSide; ++southOffset) {
        for (int eastOffset = 0; eastOffset < verticesPerSide; ++eastOffset) {
            const double elevationMeters = detail::sampleSurfaceCollisionCornerElevationMeters(
                explorer, *relief, planetary, radiusMeters, minimumCell + glm::ivec2{eastOffset, southOffset},
                tileTouchesDynamicOverlay, triangleHint, activeRegionalCraters, activeSingleTriangle,
                &tileTriangleCache);
            minimumElevationMeters = std::min(minimumElevationMeters, elevationMeters);
            maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
            elevations[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)] =
                static_cast<float>(elevationMeters);
        }
    }
    return detail::finalizeSurfaceCollisionTile(elevations, minimumElevationMeters, maximumElevationMeters);
}

} // namespace derivean::engine::surfaceExplorer
