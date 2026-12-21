// Cohesive 4-ring toroidal terrain & emission clipmap updater (~356 lines): coordinates ring scrolling,
// parallel tile baking, active local-flow & live bolide dirty regions, and self-healing after cascade fallback.
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"

#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"

#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-clipmap/fn/SurfaceClipmapRegionMath.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

struct GridRegionTask {
    std::uint32_t ringIndex = 0U;
    std::int64_t startGridX = 0;
    std::int64_t startGridY = 0;
    std::uint32_t widthTexels = 0U;
    std::uint32_t heightTexels = 0U;
    bool sampleActiveFlow = false;
};

constexpr std::size_t channelsPerTexel = 4U;
constexpr std::size_t texelsPerRing =
    static_cast<std::size_t>(surfaceClipmapResolution) * static_cast<std::size_t>(surfaceClipmapResolution);
constexpr double ambientSkinRefreshDeltaKelvin = 15.0;

void executeGridRegionTasks(std::span<const GridRegionTask> tasks,
                            std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings,
                            const SurfaceRelief* relief, const PlanetarySurfaceRelief* planetary,
                            const LocalSurfaceFlowSnapshot* activeFlow,
                            const engine::surfaceBolides::LiveBolideCraterLedger* activeLiveBolides,
                            const SurfaceExplorer& explorer, double radiusMeters, core::WorkQueue* workQueue) {
    struct TileJob {
        std::size_t taskIndex = 0U;
        std::uint32_t offsetX = 0U;
        std::uint32_t offsetY = 0U;
        std::uint32_t widthTexels = 0U;
        std::uint32_t heightTexels = 0U;
    };

    // Emit heaviest rings first (Ring 3 -> Ring 2 -> Ring 1 -> Ring 0) and dispatch tile jobs directly to WorkQueue
    // without outer double-chunking so slow coarse tiles never stall a single worker at the tail.
    constexpr std::array<std::uint32_t, surfaceClipmapRingCount> tileEdgeTexelsByRing{16U, 8U, 8U, 4U};
    std::vector<TileJob> tileJobs;
    for (std::uint32_t ringCursor = surfaceClipmapRingCount; ringCursor > 0U; --ringCursor) {
        const std::uint32_t targetRingIndex = ringCursor - 1U;
        for (std::size_t taskIndex = 0U; taskIndex < tasks.size(); ++taskIndex) {
            const GridRegionTask& task = tasks[taskIndex];
            if (task.ringIndex != targetRingIndex) {
                continue;
            }
            const std::uint32_t tileEdge = tileEdgeTexelsByRing[task.ringIndex];
            for (std::uint32_t offsetY = 0U; offsetY < task.heightTexels; offsetY += tileEdge) {
                const std::uint32_t tileHeight = std::min(tileEdge, task.heightTexels - offsetY);
                for (std::uint32_t offsetX = 0U; offsetX < task.widthTexels; offsetX += tileEdge) {
                    const std::uint32_t tileWidth = std::min(tileEdge, task.widthTexels - offsetX);
                    tileJobs.push_back({taskIndex, offsetX, offsetY, tileWidth, tileHeight});
                }
            }
        }
    }

    const auto evaluateTileJob = [&](std::size_t jobIndex) noexcept {
        thread_local std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
        thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
        const TileJob& job = tileJobs[jobIndex];
        const GridRegionTask& task = tasks[job.taskIndex];
        auto& ring = rings[task.ringIndex];
        const double spacingMeters = surfaceClipmapTexelSpacingsMeters[task.ringIndex];
        const std::int64_t tileStartGridX = task.startGridX + static_cast<std::int64_t>(job.offsetX);
        const std::int64_t tileStartGridY = task.startGridY + static_cast<std::int64_t>(job.offsetY);
        const glm::dvec2 minimumChartMeters{static_cast<double>(tileStartGridX) * spacingMeters,
                                            static_cast<double>(tileStartGridY) * spacingMeters};
        const glm::dvec2 maximumChartMeters{
            static_cast<double>(tileStartGridX + static_cast<std::int64_t>(job.widthTexels)) * spacingMeters,
            static_cast<double>(tileStartGridY + static_cast<std::int64_t>(job.heightTexels)) * spacingMeters};
        regionalImpactCraters.valid = false;
        SingleDelaunayTriangleRegion singleTriangleRegion{};
        if (planetary != nullptr) {
            prepareChartRegionImpactCraters(*planetary, explorer, radiusMeters, minimumChartMeters, maximumChartMeters,
                                            regionalImpactCraters, &hintTriangleIndex, &singleTriangleRegion);
        }
        const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
            regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
        const SingleDelaunayTriangleRegion* activeSingleTriangle =
            singleTriangleRegion.valid ? &singleTriangleRegion : nullptr;
        const bool tileOverlapsLiveBolides =
            activeLiveBolides != nullptr &&
            engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(*activeLiveBolides, explorer, radiusMeters,
                                                                        minimumChartMeters, maximumChartMeters, false);

        for (std::uint32_t localY = 0U; localY < job.heightTexels; ++localY) {
            const std::int64_t gridY = tileStartGridY + static_cast<std::int64_t>(localY);
            const std::uint32_t texelY = static_cast<std::uint32_t>(gridY) & surfaceClipmapResolutionMask;
            const double chartSouthMeters = (static_cast<double>(gridY) + 0.5) * spacingMeters;
            std::uint16_t* rowPointer = ring.texelsHalfFloat.data() +
                                        static_cast<std::size_t>(texelY) * surfaceClipmapResolution * channelsPerTexel;
            std::uint8_t* albedoRowPointer = ring.albedoRgba8.data() + static_cast<std::size_t>(texelY) *
                                                                           surfaceClipmapResolution * channelsPerTexel;

            for (std::uint32_t localX = 0U; localX < job.widthTexels; ++localX) {
                const std::int64_t gridX = tileStartGridX + static_cast<std::int64_t>(localX);
                const std::uint32_t texelX = static_cast<std::uint32_t>(gridX) & surfaceClipmapResolutionMask;
                const double chartEastMeters = (static_cast<double>(gridX) + 0.5) * spacingMeters;
                const std::size_t texelOffset = static_cast<std::size_t>(texelX) * channelsPerTexel;
                sampleSurfaceClipmapTexel(relief, planetary, activeFlow, task.sampleActiveFlow, explorer, radiusMeters,
                                          {chartEastMeters, chartSouthMeters}, ring.baseElevationMeters,
                                          hintTriangleIndex, rowPointer + texelOffset, albedoRowPointer + texelOffset,
                                          activeRegionalCraters, activeSingleTriangle, tileOverlapsLiveBolides,
                                          spacingMeters);
            }
        }
    };

    if (workQueue != nullptr && tileJobs.size() >= 2U) {
        workQueue->runBatch(tileJobs.size(), evaluateTileJob);
    } else {
        for (std::size_t jobIndex = 0U; jobIndex < tileJobs.size(); ++jobIndex) {
            evaluateTileJob(jobIndex);
        }
    }
}

} // namespace

SurfaceClipmapUpdateResult updateSurfaceClipmapRings(
    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings, SurfaceClipmapTrackingState& tracking,
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief, core::WorkQueue* workQueue) {
    SurfaceClipmapUpdateResult result{};
    const PlanetarySurfaceRelief* planetary =
        relief != nullptr && relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)
            ? relief->planetaryCells.get()
            : nullptr;
    const LocalSurfaceFlowSnapshot* activeFlow =
        relief != nullptr && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)
            ? relief->localFlow.get()
            : nullptr;
    const engine::surfaceBolides::LiveBolideCraterLedger* activeLiveBolides =
        relief != nullptr && relief->liveBolideCraters &&
                engine::surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get())
            ? relief->liveBolideCraters.get()
            : nullptr;

    const SurfaceChunkCacheIdentity currentBaseIdentity = makeSurfaceChunkCacheIdentity(explorer, radiusMeters, relief);
    const bool baseChanged = !tracking.hasBaseIdentity || !(currentBaseIdentity == tracking.baseIdentity);
    const double currentAmbientSkinKelvin = activeFlow != nullptr ? activeFlow->ambientSkinTemperatureKelvin : 0.0;
    const bool ambientSkinShifted =
        std::abs(currentAmbientSkinKelvin - tracking.lastBakedAmbientSkinTemperatureKelvin) >
        ambientSkinRefreshDeltaKelvin;
    const bool activeFlowPresenceChanged = tracking.hadActiveFlow != (activeFlow != nullptr);
    bool flowAnchorChanged = false;
    bool flowPatchRevisionChanged = false;
    if (activeFlow != nullptr) {
        const DynamicFlowAnchorIdentity anchorIdentity = makeDynamicFlowAnchorIdentity(*activeFlow);
        flowAnchorChanged = !tracking.hasFlowAnchorIdentity || !(anchorIdentity == tracking.flowAnchorIdentity);
        flowPatchRevisionChanged = flowAnchorChanged || activeFlowPresenceChanged ||
                                   (activeFlow->patchRevision != tracking.lastFlowPatchRevision);
        tracking.flowAnchorIdentity = anchorIdentity;
        tracking.hasFlowAnchorIdentity = true;
        tracking.lastFlowPatchRevision = activeFlow->patchRevision;
    } else {
        tracking.hasFlowAnchorIdentity = false;
        tracking.lastFlowPatchRevision = 0U;
    }
    const bool liveBolidePresenceChanged = tracking.hadActiveLiveBolides != (activeLiveBolides != nullptr);
    const std::uint64_t currentLiveBolideLedgerRevision =
        activeLiveBolides != nullptr ? activeLiveBolides->ledgerRevision : 0U;
    const std::uint64_t currentLiveBolideThermalRevision =
        activeLiveBolides != nullptr ? activeLiveBolides->thermalBucketRevision : 0U;
    const bool liveBolideLedgerChanged =
        liveBolidePresenceChanged ||
        (activeLiveBolides != nullptr && currentLiveBolideLedgerRevision != tracking.lastLiveBolideLedgerRevision);
    const bool liveBolideThermalChanged =
        activeLiveBolides != nullptr && currentLiveBolideThermalRevision != tracking.lastLiveBolideThermalRevision;
    tracking.hadActiveLiveBolides = (activeLiveBolides != nullptr);
    tracking.lastLiveBolideLedgerRevision = currentLiveBolideLedgerRevision;
    tracking.lastLiveBolideThermalRevision = currentLiveBolideThermalRevision;

    const bool fullResetRequired = baseChanged || ambientSkinShifted;
    const bool flowOverlayInvalidated = activeFlowPresenceChanged || flowAnchorChanged;
    if (fullResetRequired) {
        tracking.baseIdentity = currentBaseIdentity;
        tracking.hasBaseIdentity = true;
        tracking.lastBakedAmbientSkinTemperatureKelvin = currentAmbientSkinKelvin;
    }
    tracking.hadActiveFlow = (activeFlow != nullptr);

    const double observerElevationMeters =
        hasActiveAbsoluteFlightElevation(explorer)
            ? (explorer.absoluteFlightElevationMeters - explorer.altitudeMeters)
            : readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
    const bool highSpeedFlight = isHighSpeedRegionalCascadeFlight(explorer);
    const std::int64_t halfResolution = static_cast<std::int64_t>(surfaceClipmapResolution / 2U);
    std::vector<GridRegionTask> tasks;
    tasks.reserve(12U);

    for (std::uint32_t ringIndex = 0U; ringIndex < surfaceClipmapRingCount; ++ringIndex) {
        auto& ring = rings[ringIndex];
        if (ring.texelsHalfFloat.size() != texelsPerRing * channelsPerTexel ||
            ring.albedoRgba8.size() != texelsPerRing * channelsPerTexel) {
            ring.texelsHalfFloat.assign(texelsPerRing * channelsPerTexel, 0U);
            ring.albedoRgba8.assign(texelsPerRing * channelsPerTexel, 0U);
            ring.initialized = false;
            ring.builtWithNonBlockingFallback = false;
        }
        const double spacingMeters = surfaceClipmapTexelSpacingsMeters[ringIndex];
        const std::int64_t targetOriginX =
            static_cast<std::int64_t>(std::floor(explorer.chartMeters.x / spacingMeters)) - halfResolution;
        const std::int64_t targetOriginY =
            static_cast<std::int64_t>(std::floor(explorer.chartMeters.y / spacingMeters)) - halfResolution;
        const bool ringCanOverlapFlow = activeFlow != nullptr && ringIndex <= 1U;

        const glm::dvec2 ringMinimumMeters{static_cast<double>(targetOriginX) * spacingMeters,
                                           static_cast<double>(targetOriginY) * spacingMeters};
        const glm::dvec2 ringMaximumMeters =
            ringMinimumMeters + glm::dvec2{static_cast<double>(surfaceClipmapResolution) * spacingMeters};
        const bool cascadeWarmForRing =
            planetary == nullptr || hasWarmRegionalCascadeForChartBounds(*planetary, explorer, radiusMeters,
                                                                         ringMinimumMeters, ringMaximumMeters);
        const bool fallbackRingNeedsHeal =
            ring.builtWithNonBlockingFallback && (!highSpeedFlight || cascadeWarmForRing);

        const bool elevationRebaseRequired =
            !ring.initialized || std::abs(observerElevationMeters - ring.baseElevationMeters) >
                                     surfaceClipmapBaseElevationRebaseThresholdMeters;
        const bool liveBolideThermalRefresh =
            !liveBolideLedgerChanged && liveBolideThermalChanged &&
            (ring.hasEmission ||
             engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(*activeLiveBolides, explorer, radiusMeters,
                                                                         ringMinimumMeters, ringMaximumMeters, true));
        const std::int64_t oldOriginX = ring.originGridX;
        const std::int64_t oldOriginY = ring.originGridY;
        const std::int64_t deltaX = targetOriginX - oldOriginX;
        const std::int64_t deltaY = targetOriginY - oldOriginY;
        const bool fullRingRebuild = fullResetRequired || elevationRebaseRequired || fallbackRingNeedsHeal ||
                                     liveBolideLedgerChanged || liveBolideThermalRefresh ||
                                     (flowOverlayInvalidated && ringIndex <= 1U) ||
                                     std::abs(deltaX) >= static_cast<std::int64_t>(surfaceClipmapResolution) ||
                                     std::abs(deltaY) >= static_cast<std::int64_t>(surfaceClipmapResolution);

        if (fullRingRebuild) {
            ring.originGridX = targetOriginX;
            ring.originGridY = targetOriginY;
            ring.baseElevationMeters = observerElevationMeters;
            ring.initialized = true;
            ring.builtWithNonBlockingFallback = highSpeedFlight && !cascadeWarmForRing;
            tasks.push_back({ringIndex, targetOriginX, targetOriginY, surfaceClipmapResolution,
                             surfaceClipmapResolution, ringCanOverlapFlow});
            result.dirtyRectangles.push_back({ringIndex, 0U, 0U, surfaceClipmapResolution, surfaceClipmapResolution});
            result.updatedTexelCount += texelsPerRing;
            continue;
        }

        const auto enqueueWrappedRegion = [&](std::int64_t startX, std::int64_t startY, std::uint32_t width,
                                              std::uint32_t height, bool sampleFlow) {
            tasks.push_back({ringIndex, startX, startY, width, height, sampleFlow});
            appendWrappedClipmapDirtyRectangles(result.dirtyRectangles, ringIndex, startX, startY, width, height);
            result.updatedTexelCount += static_cast<std::size_t>(width) * height;
        };
        if (deltaX != 0 || deltaY != 0) {
            if (highSpeedFlight && !cascadeWarmForRing) {
                ring.builtWithNonBlockingFallback = true;
            }
            ring.originGridX = targetOriginX;
            ring.originGridY = targetOriginY;
            const std::uint32_t verticalStripHeight = deltaY != 0 ? static_cast<std::uint32_t>(std::abs(deltaY)) : 0U;
            if (deltaY != 0) {
                const std::int64_t stripStartY =
                    deltaY > 0 ? (targetOriginY + static_cast<std::int64_t>(surfaceClipmapResolution) - deltaY)
                               : targetOriginY;
                enqueueWrappedRegion(targetOriginX, stripStartY, surfaceClipmapResolution, verticalStripHeight,
                                     ringCanOverlapFlow);
            }
            if (deltaX != 0 && verticalStripHeight < surfaceClipmapResolution) {
                const std::uint32_t stripWidth = static_cast<std::uint32_t>(std::abs(deltaX));
                const std::int64_t stripStartX =
                    deltaX > 0 ? (targetOriginX + static_cast<std::int64_t>(surfaceClipmapResolution) - deltaX)
                               : targetOriginX;
                const std::int64_t stripStartY =
                    deltaY < 0 ? (targetOriginY + static_cast<std::int64_t>(verticalStripHeight)) : targetOriginY;
                const std::uint32_t remainingHeight = surfaceClipmapResolution - verticalStripHeight;
                enqueueWrappedRegion(stripStartX, stripStartY, stripWidth, remainingHeight, ringCanOverlapFlow);
            }
        }

        if (ringCanOverlapFlow && flowPatchRevisionChanged) {
            std::int64_t flowStartX = 0;
            std::int64_t flowStartY = 0;
            std::uint32_t flowWidth = 0U;
            std::uint32_t flowHeight = 0U;
            if (computeLocalFlowClipmapGridRange(*activeFlow, explorer, radiusMeters, ring, spacingMeters, flowStartX,
                                                 flowStartY, flowWidth, flowHeight)) {
                // Clip the local-flow dirty rectangle to the retained (unscrolled) ring interior so scroll strips
                // (which already bake with sampleFlow = true) and flow updates never write overlapping texels
                // concurrently inside the parallel WorkQueue tile batch.
                const std::int64_t resolutionSigned = static_cast<std::int64_t>(surfaceClipmapResolution);
                const std::int64_t retainedStartX = std::max(targetOriginX, oldOriginX);
                const std::int64_t retainedEndX =
                    std::min(targetOriginX + resolutionSigned, oldOriginX + resolutionSigned);
                const std::int64_t retainedStartY = std::max(targetOriginY, oldOriginY);
                const std::int64_t retainedEndY =
                    std::min(targetOriginY + resolutionSigned, oldOriginY + resolutionSigned);
                const std::int64_t clippedStartX = std::max(flowStartX, retainedStartX);
                const std::int64_t clippedEndX =
                    std::min(flowStartX + static_cast<std::int64_t>(flowWidth), retainedEndX);
                const std::int64_t clippedStartY = std::max(flowStartY, retainedStartY);
                const std::int64_t clippedEndY =
                    std::min(flowStartY + static_cast<std::int64_t>(flowHeight), retainedEndY);
                if (clippedStartX < clippedEndX && clippedStartY < clippedEndY) {
                    enqueueWrappedRegion(clippedStartX, clippedStartY,
                                         static_cast<std::uint32_t>(clippedEndX - clippedStartX),
                                         static_cast<std::uint32_t>(clippedEndY - clippedStartY), true);
                }
            }
        }
    }

    if (!tasks.empty()) {
        executeGridRegionTasks(tasks, rings, relief, planetary, activeFlow, activeLiveBolides, explorer, radiusMeters,
                               workQueue);
        for (std::uint32_t ringIndex = 0U; ringIndex < surfaceClipmapRingCount; ++ringIndex) {
            bool ringUpdated = false;
            for (const GridRegionTask& task : tasks) {
                if (task.ringIndex == ringIndex) {
                    ringUpdated = true;
                    break;
                }
            }
            if (!ringUpdated) {
                continue;
            }
            const auto& texels = rings[ringIndex].texelsHalfFloat;
            rings[ringIndex].hasEmission = false;
            for (std::size_t index = 0U; index < texels.size(); index += channelsPerTexel) {
                if (texels[index + 1U] != 0U || texels[index + 2U] != 0U || texels[index + 3U] != 0U) {
                    rings[ringIndex].hasEmission = true;
                    break;
                }
            }
        }
    }
    result.uniforms = buildSurfaceClipmapUniforms(rings);
    return result;
}

} // namespace derivean::render::world
