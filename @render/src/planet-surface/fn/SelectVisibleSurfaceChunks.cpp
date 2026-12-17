#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"

#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::render::world {

void selectVisibleSurfaceChunks(const engine::surfaceExplorer::SurfaceChunkStream& stream,
                                const engine::surfaceExplorer::SurfaceExplorerView& view, double planetRadiusMeters,
                                double tangentOfHalfViewAngle, double aspectRatio, std::vector<glm::vec4>& visible,
                                const engine::surfaceExplorer::SurfaceRelief* relief,
                                const engine::surfaceExplorer::SurfaceExplorer* explorer,
                                SurfaceChunkCullingCache* cullingCache, core::WorkQueue* workQueue) {
    visible.clear();
    const double tangentHorizontal = tangentOfHalfViewAngle * aspectRatio;
    const double horizontalMarginScale = std::hypot(1.0, tangentHorizontal);
    const double verticalMarginScale = std::hypot(1.0, tangentOfHalfViewAngle);
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const glm::dvec3 planetOffset{0.0, planetRadiusMeters, 0.0};
    const glm::dvec3 observerFromCenter = view.eyeMeters + planetOffset;
    const double observerRadius = glm::length(observerFromCenter);
    const glm::dvec3 observerDirection = observerFromCenter / observerRadius;

    double staticGlobalMinimumElevation = 0.0;
    double staticGlobalMaximumElevation = 0.0;
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary = nullptr;
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* localFlow = nullptr;
    if (relief != nullptr) {
        using engine::surfaceExplorer::surfaceVoxelColumnElevationMeters;
        using engine::surfaceExplorer::surfaceVoxelHeightMeters;
        staticGlobalMinimumElevation = staticGlobalMaximumElevation =
            surfaceVoxelColumnElevationMeters(relief->reference);
        if (engine::surfaceExplorer::hasSurfaceGap(relief->reference)) {
            staticGlobalMinimumElevation = relief->reference.floorLayer * surfaceVoxelHeightMeters;
        }
        if (relief->planetaryCells &&
            engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
            planetary = &*relief->planetaryCells;
            const double craterAndCascadeLowerMargin =
                (planetary->hasImpactCraters || (planetary->usesCrustalSurfaceGrid && !planetary->isUniformElevation))
                    ? 4'000.0
                    : 0.0;
            const double craterAndCascadeUpperMargin =
                (planetary->hasImpactCraters || (planetary->usesCrustalSurfaceGrid && !planetary->isUniformElevation))
                    ? 2'500.0
                    : 0.0;
            staticGlobalMinimumElevation =
                std::min(staticGlobalMinimumElevation,
                         planetary->minimumTopLayer * surfaceVoxelHeightMeters - craterAndCascadeLowerMargin);
            staticGlobalMaximumElevation =
                std::max(staticGlobalMaximumElevation,
                         planetary->maximumTopLayer * surfaceVoxelHeightMeters + craterAndCascadeUpperMargin);
        }
        if (relief->localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) {
            localFlow = relief->localFlow.get();
        }
    }
    const double globalMinimumElevation =
        localFlow != nullptr ? std::min(staticGlobalMinimumElevation, localFlow->minimumElevationMeters - 1.0)
                             : staticGlobalMinimumElevation;
    const double globalMaximumElevation =
        localFlow != nullptr ? std::max(staticGlobalMaximumElevation, localFlow->maximumElevationMeters + 1.0)
                             : staticGlobalMaximumElevation;

    const bool useCullingCache = cullingCache != nullptr && explorer != nullptr;
    if (useCullingCache) {
        const SurfaceChunkCacheIdentity currentIdentity =
            makeSurfaceChunkCacheIdentity(*explorer, planetRadiusMeters, relief);
        if (!cullingCache->hasIdentity || !(cullingCache->identity == currentIdentity)) {
            cullingCache->entries.clear();
            cullingCache->identity = currentIdentity;
            cullingCache->hasIdentity = true;
        }
        ++cullingCache->frameCounter;
    }

    std::vector<SurfaceChunkCullingBounds> resolvedBounds;
    resolveStreamChunkCullingBounds(stream.chunks, planetRadiusMeters, staticGlobalMinimumElevation,
                                    staticGlobalMaximumElevation, planetary, explorer, cullingCache, workQueue,
                                    resolvedBounds);

    const double occluderRadius = planetRadiusMeters + globalMinimumElevation;
    const double maximumSurfaceRadius = planetRadiusMeters + globalMaximumElevation;
    const double horizonAngle = std::acos(std::clamp(occluderRadius / observerRadius, -1.0, 1.0)) +
                                std::acos(std::clamp(occluderRadius / maximumSurfaceRadius, -1.0, 1.0)) + 0.015;

    for (std::size_t index = 0U; index < stream.chunks.size(); ++index) {
        const auto& chunk = stream.chunks[index];
        const auto& bounds = resolvedBounds[index];
        const double centerAngle =
            std::acos(std::clamp(glm::dot(bounds.centerDirectionUnit, observerDirection), -1.0, 1.0));
        if (centerAngle - bounds.chunkAngularRadiusRadians > horizonAngle) {
            continue;
        }

        double effectiveBoundingRadius = bounds.boundingRadiusMeters;
        if (explorer != nullptr && localFlow != nullptr && chunk.edgeMeters < 65536) {
            const double west = static_cast<double>(chunk.westMeters);
            const double north = static_cast<double>(chunk.northMeters);
            const double edge = static_cast<double>(chunk.edgeMeters);
            if (engine::surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(
                    *localFlow, *explorer, planetRadiusMeters, {west, north}, {west + edge, north + edge})) {
                const double lowerExpansion =
                    std::max(0.0, bounds.minimumElevationMeters - (localFlow->minimumElevationMeters - 1.0));
                const double upperExpansion =
                    std::max(0.0, (localFlow->maximumElevationMeters + 1.0) - bounds.maximumElevationMeters);
                effectiveBoundingRadius += std::max(lowerExpansion, upperExpansion);
            }
        }

        if (explorer != nullptr && relief != nullptr && relief->liveBolideCraters &&
            engine::surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get()) &&
            chunk.edgeMeters < 65536) {
            const double west = static_cast<double>(chunk.westMeters);
            const double north = static_cast<double>(chunk.northMeters);
            const double edge = static_cast<double>(chunk.edgeMeters);
            effectiveBoundingRadius += engine::surfaceBolides::computeLiveBolideCraterVerticalExpansionMeters(
                *relief->liveBolideCraters, *explorer, planetRadiusMeters, {west, north}, {west + edge, north + edge});
        }
        if (explorer != nullptr && relief != nullptr && relief->liveSeismicEdits &&
            engine::seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get()) &&
            chunk.edgeMeters < 65536) {
            const double west = static_cast<double>(chunk.westMeters);
            const double north = static_cast<double>(chunk.northMeters);
            const double edge = static_cast<double>(chunk.edgeMeters);
            effectiveBoundingRadius += engine::seismicMechanics::computeLiveSeismicVerticalExpansionMeters(
                *relief->liveSeismicEdits, *explorer, planetRadiusMeters, {west, north}, {west + edge, north + edge});
        }

        const glm::dvec3 relative = bounds.boundingCenterMeters - view.eyeMeters;
        const double depth = glm::dot(relative, view.look);
        if (depth < -effectiveBoundingRadius ||
            std::abs(glm::dot(relative, view.right)) >
                depth * tangentHorizontal + effectiveBoundingRadius * horizontalMarginScale ||
            std::abs(glm::dot(relative, viewUp)) >
                depth * tangentOfHalfViewAngle + effectiveBoundingRadius * verticalMarginScale) {
            continue;
        }

        const unsigned encodedEdgeFlags =
            static_cast<unsigned>(chunk.coarseEdges) | (static_cast<unsigned>(chunk.fineEdges) << 4U);
        visible.emplace_back(static_cast<float>(chunk.westMeters), static_cast<float>(chunk.northMeters),
                             static_cast<float>(chunk.edgeMeters), static_cast<float>(encodedEdgeFlags));
    }
}

} // namespace derivean::render::world
