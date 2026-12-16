// Cohesive 4-ring toroidal terrain & emission clipmap updater (~268 lines): coordinates ring scrolling,
// parallel row baking, active local-flow dirty regions, and self-healing after high-speed cascade fallback.
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"

#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-clipmap/fn/SurfaceClipmapRegionMath.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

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
                            const LocalSurfaceFlowSnapshot* activeFlow, const SurfaceExplorer& explorer,
                            double radiusMeters, core::WorkQueue* workQueue) {
    struct RowJob {
        std::size_t taskIndex = 0U;
        std::uint32_t rowOffset = 0U;
    };

    std::vector<RowJob> rowJobs;
    std::size_t totalRows = 0U;
    for (const GridRegionTask& task : tasks) {
        totalRows += task.heightTexels;
    }
    rowJobs.reserve(totalRows);
    for (std::size_t taskIndex = 0U; taskIndex < tasks.size(); ++taskIndex) {
        for (std::uint32_t rowOffset = 0U; rowOffset < tasks[taskIndex].heightTexels; ++rowOffset) {
            rowJobs.push_back({taskIndex, rowOffset});
        }
    }

    const auto evaluateRowBatch = [&](std::size_t beginJob, std::size_t endJob) noexcept {
        std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
        for (std::size_t jobIndex = beginJob; jobIndex < endJob; ++jobIndex) {
            const RowJob& job = rowJobs[jobIndex];
            const GridRegionTask& task = tasks[job.taskIndex];
            auto& ring = rings[task.ringIndex];
            const double spacingMeters = surfaceClipmapTexelSpacingsMeters[task.ringIndex];
            const std::int64_t gridY = task.startGridY + static_cast<std::int64_t>(job.rowOffset);
            const std::uint32_t texelY = static_cast<std::uint32_t>(gridY) & surfaceClipmapResolutionMask;
            const double chartSouthMeters = (static_cast<double>(gridY) + 0.5) * spacingMeters;
            std::uint16_t* rowPointer = ring.texelsHalfFloat.data() +
                                        static_cast<std::size_t>(texelY) * surfaceClipmapResolution * channelsPerTexel;
            std::uint8_t* albedoRowPointer = ring.albedoRgba8.data() + static_cast<std::size_t>(texelY) *
                                                                           surfaceClipmapResolution * channelsPerTexel;

            for (std::uint32_t columnOffset = 0U; columnOffset < task.widthTexels; ++columnOffset) {
                const std::int64_t gridX = task.startGridX + static_cast<std::int64_t>(columnOffset);
                const std::uint32_t texelX = static_cast<std::uint32_t>(gridX) & surfaceClipmapResolutionMask;
                const double chartEastMeters = (static_cast<double>(gridX) + 0.5) * spacingMeters;
                const std::size_t texelOffset = static_cast<std::size_t>(texelX) * channelsPerTexel;
                sampleSurfaceClipmapTexel(relief, planetary, activeFlow, task.sampleActiveFlow, explorer, radiusMeters,
                                          {chartEastMeters, chartSouthMeters}, ring.baseElevationMeters,
                                          hintTriangleIndex, rowPointer + texelOffset, albedoRowPointer + texelOffset);
            }
        }
    };

    constexpr std::size_t rowsPerParallelBatch = 16U;
    if (workQueue != nullptr && rowJobs.size() >= 2U * rowsPerParallelBatch) {
        const std::size_t batchCount = (rowJobs.size() + rowsPerParallelBatch - 1U) / rowsPerParallelBatch;
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::size_t beginJob = batchIndex * rowsPerParallelBatch;
            const std::size_t endJob = std::min(beginJob + rowsPerParallelBatch, rowJobs.size());
            evaluateRowBatch(beginJob, endJob);
        });
    } else {
        evaluateRowBatch(0U, rowJobs.size());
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
        const std::int64_t deltaX = targetOriginX - ring.originGridX;
        const std::int64_t deltaY = targetOriginY - ring.originGridY;
        const bool fullRingRebuild = fullResetRequired || elevationRebaseRequired || fallbackRingNeedsHeal ||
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
            if (deltaY != 0) {
                const std::uint32_t stripHeight = static_cast<std::uint32_t>(std::abs(deltaY));
                const std::int64_t stripStartY =
                    deltaY > 0 ? (targetOriginY + static_cast<std::int64_t>(surfaceClipmapResolution) - deltaY)
                               : targetOriginY;
                enqueueWrappedRegion(targetOriginX, stripStartY, surfaceClipmapResolution, stripHeight,
                                     ringCanOverlapFlow);
            }
            if (deltaX != 0) {
                const std::uint32_t stripWidth = static_cast<std::uint32_t>(std::abs(deltaX));
                const std::int64_t stripStartX =
                    deltaX > 0 ? (targetOriginX + static_cast<std::int64_t>(surfaceClipmapResolution) - deltaX)
                               : targetOriginX;
                enqueueWrappedRegion(stripStartX, targetOriginY, stripWidth, surfaceClipmapResolution,
                                     ringCanOverlapFlow);
            }
        }

        if (ringCanOverlapFlow && flowPatchRevisionChanged) {
            std::int64_t flowStartX = 0;
            std::int64_t flowStartY = 0;
            std::uint32_t flowWidth = 0U;
            std::uint32_t flowHeight = 0U;
            if (computeLocalFlowClipmapGridRange(*activeFlow, explorer, radiusMeters, ring, spacingMeters, flowStartX,
                                                 flowStartY, flowWidth, flowHeight)) {
                enqueueWrappedRegion(flowStartX, flowStartY, flowWidth, flowHeight, true);
            }
        }
    }

    if (!tasks.empty()) {
        executeGridRegionTasks(tasks, rings, relief, planetary, activeFlow, explorer, radiusMeters, workQueue);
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
