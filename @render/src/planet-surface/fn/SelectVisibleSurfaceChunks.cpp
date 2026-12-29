#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"

#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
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
            const bool hasRegionalMargins = planetary->hasImpactCraters;
            const bool hasActiveLandforms =
                planetary->processFields.valid && planetary->processFields.hasActiveMultiscaleLandforms;
            const double basaltCrustMargin =
                (!hasRegionalMargins && !hasActiveLandforms && planetary->hasSolidifiedBasaltCrust) ? 12.0 : 0.0;
            constexpr double regionalArchetypeReliefMarginMeters = 1'800.0;
            const double craterAndCascadeLowerMargin =
                std::max(regionalArchetypeReliefMarginMeters,
                         (hasRegionalMargins ? 4'000.0 : 0.0) + (hasActiveLandforms ? 1'250.0 : 0.0) + basaltCrustMargin);
            const double craterAndCascadeUpperMargin =
                std::max(regionalArchetypeReliefMarginMeters,
                         (hasRegionalMargins ? 2'500.0 : 0.0) + (hasActiveLandforms ? 1'100.0 : 0.0) + basaltCrustMargin);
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
    const double rawGlobalMinimumElevation =
        localFlow != nullptr ? std::min(staticGlobalMinimumElevation, localFlow->minimumElevationMeters - 1.0)
                             : staticGlobalMinimumElevation;
    const double rawGlobalMaximumElevation =
        localFlow != nullptr ? std::max(staticGlobalMaximumElevation, localFlow->maximumElevationMeters + 1.0)
                             : staticGlobalMaximumElevation;
    const double globalMinimumElevation = std::min(rawGlobalMinimumElevation, rawGlobalMaximumElevation);
    const double globalMaximumElevation = std::max(rawGlobalMinimumElevation, rawGlobalMaximumElevation);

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

    const double occluderRadius = planetRadiusMeters + globalMinimumElevation;
    const double maximumSurfaceRadius = planetRadiusMeters + globalMaximumElevation;
    const double horizonAngle = std::acos(std::clamp(occluderRadius / observerRadius, -1.0, 1.0)) +
                                std::acos(std::clamp(occluderRadius / maximumSurfaceRadius, -1.0, 1.0)) + 0.015;

    // Pre-filter stream chunks with the exact elevation-independent horizon test and a mathematically guaranteed
    // conservative global-elevation bounding sphere BEFORE resolving 5/9-point crater culling bounds.
    const bool hasLiveBolideCraters =
        explorer != nullptr && relief != nullptr && relief->liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get());
    const bool hasLiveSeismicEdits =
        explorer != nullptr && relief != nullptr && relief->liveSeismicEdits &&
        engine::seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get());
    const double globalElevationSpan = std::max(0.0, globalMaximumElevation - globalMinimumElevation);

    std::vector<engine::surfaceExplorer::SurfaceChunk> candidateChunks;
    candidateChunks.reserve(stream.chunks.size());
    for (const auto& chunk : stream.chunks) {
        const double edge = static_cast<double>(chunk.edgeMeters);
        const double west = static_cast<double>(chunk.westMeters);
        const double north = static_cast<double>(chunk.northMeters);
        std::array<glm::dvec2, 5U> chartPoints{};
        std::array<glm::dvec3, 5U> sampleDirections{};
        double chunkAngularRadius = 0.0;
        computeChunkChartSampleDirections(chunk, planetRadiusMeters, chartPoints, sampleDirections,
                                          &chunkAngularRadius);
        const double centerAngle = std::acos(std::clamp(glm::dot(sampleDirections[0U], observerDirection), -1.0, 1.0));
        if (centerAngle - chunkAngularRadius > horizonAngle) {
            continue;
        }

        // Compute the global-elevation bounding sphere and inflate by 2 * globalElevationSpan (plus any live overlay
        // margin). For nested elevation intervals on chunk edges < 65,536 m (normal deviation epsilon <= 65536 /
        // (sqrt(2) * R)), tightCenter shift + tightRadius excess + optional localFlow expansion is strictly bounded by
        // (1.5 + (2 * sqrt(3) + 0.5) * epsilon) * S < 1.53 * S < 2.0 * S, guaranteeing zero false frustum culling.
        glm::dvec3 globalBoxCenter{};
        double globalBoundingRadius = 0.0;
        computeChunkBoundingSphereForSamples(chartPoints, sampleDirections, planetRadiusMeters, globalMinimumElevation,
                                             globalMaximumElevation, globalBoxCenter, globalBoundingRadius);
        double conservativeRadius = globalBoundingRadius + 2.0 * globalElevationSpan;
        if (hasLiveBolideCraters && chunk.edgeMeters < 65536) {
            conservativeRadius += engine::surfaceBolides::computeLiveBolideCraterVerticalExpansionMeters(
                *relief->liveBolideCraters, *explorer, planetRadiusMeters, {west, north}, {west + edge, north + edge});
        }
        if (hasLiveSeismicEdits && chunk.edgeMeters < 65536) {
            conservativeRadius += engine::seismicMechanics::computeLiveSeismicVerticalExpansionMeters(
                *relief->liveSeismicEdits, *explorer, planetRadiusMeters, {west, north}, {west + edge, north + edge});
        }
        const glm::dvec3 conservativeRelative = globalBoxCenter - view.eyeMeters;
        const double conservativeDepth = glm::dot(conservativeRelative, view.look);
        if (conservativeDepth < -conservativeRadius ||
            std::abs(glm::dot(conservativeRelative, view.right)) >
                conservativeDepth * tangentHorizontal + conservativeRadius * horizontalMarginScale ||
            std::abs(glm::dot(conservativeRelative, viewUp)) >
                conservativeDepth * tangentOfHalfViewAngle + conservativeRadius * verticalMarginScale) {
            continue;
        }
        candidateChunks.push_back(chunk);
    }

    std::vector<SurfaceChunkCullingBounds> resolvedBounds;
    resolveStreamChunkCullingBounds(candidateChunks, planetRadiusMeters, staticGlobalMinimumElevation,
                                    staticGlobalMaximumElevation, planetary, explorer, cullingCache, workQueue,
                                    resolvedBounds);

    for (std::size_t index = 0U; index < candidateChunks.size(); ++index) {
        const auto& chunk = candidateChunks[index];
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
