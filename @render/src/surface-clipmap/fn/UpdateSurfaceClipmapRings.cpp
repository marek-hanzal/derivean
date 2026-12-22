#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"

#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-clipmap/fn/BakeSurfaceClipmapRegions.hpp"
#include "surface-clipmap/fn/SurfaceClipmapRegionMath.hpp"
#include "surface-clipmap/schema/SurfaceClipmapGridRegionTask.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

constexpr std::size_t channelsPerTexel = 4U;
constexpr std::size_t texelsPerRing =
    static_cast<std::size_t>(surfaceClipmapResolution) * static_cast<std::size_t>(surfaceClipmapResolution);
constexpr double ambientSkinRefreshDeltaKelvin = 15.0;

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
    const std::int64_t halfResolution = static_cast<std::int64_t>(surfaceClipmapResolution / 2U);
    std::vector<SurfaceClipmapGridRegionTask> tasks;
    tasks.reserve(12U);

    for (std::uint32_t ringIndex = 0U; ringIndex < surfaceClipmapRingCount; ++ringIndex) {
        auto& ring = rings[ringIndex];
        if (ring.texelsHalfFloat.size() != texelsPerRing * channelsPerTexel ||
            ring.albedoRgba8.size() != texelsPerRing * channelsPerTexel) {
            ring.texelsHalfFloat.assign(texelsPerRing * channelsPerTexel, 0U);
            ring.albedoRgba8.assign(texelsPerRing * channelsPerTexel, 0U);
            ring.initialized = false;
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
        const bool fullRingRebuild = fullResetRequired || elevationRebaseRequired || liveBolideLedgerChanged ||
                                     liveBolideThermalRefresh || (flowOverlayInvalidated && ringIndex <= 1U) ||
                                     std::abs(deltaX) >= static_cast<std::int64_t>(surfaceClipmapResolution) ||
                                     std::abs(deltaY) >= static_cast<std::int64_t>(surfaceClipmapResolution);

        if (fullRingRebuild) {
            ring.originGridX = targetOriginX;
            ring.originGridY = targetOriginY;
            ring.baseElevationMeters = observerElevationMeters;
            ring.initialized = true;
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
        bakeSurfaceClipmapGridRegions(tasks, rings, relief, planetary, activeFlow, activeLiveBolides, explorer,
                                      radiusMeters, workQueue);
    }
    result.uniforms = buildSurfaceClipmapUniforms(rings);
    return result;
}

} // namespace derivean::render::world
