#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-clipmap/fn/BakeSurfaceClipmapRegions.hpp"
#include "surface-clipmap/fn/EvaluateClipmapLiveLedgerChanges.hpp"
#include "surface-clipmap/fn/SurfaceClipmapRegionMath.hpp"
#include "surface-clipmap/fn/TrackWaterClipmapElevation.hpp"
#include "surface-clipmap/schema/SurfaceClipmapGridRegionTask.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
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
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief, core::WorkQueue* workQueue,
    bool allowStaggeredReanchorReset) {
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
    const engine::seismicMechanics::LiveSeismicLedger* activeLiveSeismicEdits =
        relief != nullptr && relief->liveSeismicEdits &&
                engine::seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get())
            ? relief->liveSeismicEdits.get()
            : nullptr;

    const SurfaceChunkCacheIdentity currentBaseIdentity = makeSurfaceChunkCacheIdentity(explorer, radiusMeters, relief);
    const bool baseChanged = !tracking.hasBaseIdentity || !(currentBaseIdentity == tracking.baseIdentity);
    const double currentAmbientSkinKelvin = activeFlow != nullptr ? activeFlow->ambientSkinTemperatureKelvin : 0.0;
    const bool ambientSkinShifted =
        std::abs(currentAmbientSkinKelvin - tracking.lastBakedAmbientSkinTemperatureKelvin) >
        ambientSkinRefreshDeltaKelvin;
    const bool hadPreviousFlowFootprint = tracking.hasLastFlowFootprint;
    const glm::dvec3 previousFlowCenterDirection = tracking.lastFlowCenterDirectionUnit;
    const double previousFlowHalfExtentMeters = tracking.lastFlowHalfExtentMeters;
    const double previousFlowCellSpacingMeters = tracking.lastFlowCellSpacingMeters;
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
        tracking.lastFlowCenterDirectionUnit = activeFlow->centerDirectionUnit;
        tracking.lastFlowHalfExtentMeters = activeFlow->halfExtentMeters;
        tracking.lastFlowCellSpacingMeters = activeFlow->cellSpacingMeters;
        tracking.hasLastFlowFootprint = true;
    } else {
        tracking.hasFlowAnchorIdentity = false;
        tracking.lastFlowPatchRevision = 0U;
        tracking.hasLastFlowFootprint = false;
    }
    const detail::ClipmapLiveLedgerChanges liveLedgerChanges =
        detail::evaluateAndRecordClipmapLiveLedgerChanges(tracking, activeLiveBolides, activeLiveSeismicEdits);

    const bool fullResetRequired = baseChanged || ambientSkinShifted;
    const bool isReanchorBaseShift = baseChanged && !ambientSkinShifted && tracking.hasBaseIdentity &&
                                     isChartReanchorIdentityTransition(tracking.baseIdentity, currentBaseIdentity);
    const detail::ClipmapFlowRefreshPolicy flowRefreshPolicy = detail::resolveClipmapFlowRefreshPolicy(
        rings, tracking, currentBaseIdentity, currentAmbientSkinKelvin, activeFlow, baseChanged, ambientSkinShifted,
        activeFlowPresenceChanged, flowAnchorChanged, flowPatchRevisionChanged, liveLedgerChanges.anyLedgerChanged(),
        allowStaggeredReanchorReset, isReanchorBaseShift);
    const bool flowOverlayInvalidated = flowRefreshPolicy.flowOverlayInvalidated;
    flowPatchRevisionChanged = flowRefreshPolicy.flowPatchRevisionChanged;
    const std::uint32_t staggeredTargetRing = detail::resolveStaggeredClipmapTargetRing(rings, tracking);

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
        if (tracking.staggeredRingResetActive && !ring.initialized && ringIndex != staggeredTargetRing) {
            continue;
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
            activeLiveBolides != nullptr && !liveLedgerChanges.bolideLedgerChanged &&
            liveLedgerChanges.bolideThermalChanged &&
            (ring.hasEmission ||
             engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(*activeLiveBolides, explorer, radiusMeters,
                                                                         ringMinimumMeters, ringMaximumMeters, true));
        const bool liveSeismicThermalRefresh =
            activeLiveSeismicEdits != nullptr && !liveLedgerChanges.seismicLedgerChanged &&
            liveLedgerChanges.seismicThermalChanged &&
            (ring.hasEmission ||
             engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
                 *activeLiveSeismicEdits, explorer, radiusMeters, ringMinimumMeters, ringMaximumMeters, true));
        const std::int64_t oldOriginX = ring.originGridX;
        const std::int64_t oldOriginY = ring.originGridY;
        const std::int64_t deltaX = targetOriginX - oldOriginX;
        const std::int64_t deltaY = targetOriginY - oldOriginY;
        const bool flowInvalidationRequiresFullRebuild =
            flowOverlayInvalidated && ringIndex <= 1U &&
            ((activeFlowPresenceChanged && activeFlow == nullptr && !hadPreviousFlowFootprint) ||
             (hadPreviousFlowFootprint && glm::dot(previousFlowCenterDirection, explorer.up) <= 0.2));
        const bool fullRingRebuild = fullResetRequired || elevationRebaseRequired ||
                                     liveLedgerChanges.anyLedgerChanged() || liveBolideThermalRefresh ||
                                     liveSeismicThermalRefresh || flowInvalidationRequiresFullRebuild ||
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
                enqueueWrappedRegion(stripStartX, stripStartY, stripWidth,
                                     surfaceClipmapResolution - verticalStripHeight, ringCanOverlapFlow);
            }
        }
        if (ringIndex <= 1U && (flowOverlayInvalidated || (ringCanOverlapFlow && flowPatchRevisionChanged))) {
            const std::int64_t resolutionSigned = static_cast<std::int64_t>(surfaceClipmapResolution);
            const ClipmapGridRectangle retainedRegion{
                std::max(targetOriginX, oldOriginX),
                std::min(targetOriginX, oldOriginX) + resolutionSigned,
                std::max(targetOriginY, oldOriginY),
                std::min(targetOriginY, oldOriginY) + resolutionSigned,
            };
            if (!retainedRegion.empty()) {
                const auto enqueueRectangle = [&](const ClipmapGridRectangle& rectangle, bool sampleFlow) {
                    enqueueWrappedRegion(rectangle.startX, rectangle.startY,
                                         static_cast<std::uint32_t>(rectangle.endX - rectangle.startX),
                                         static_cast<std::uint32_t>(rectangle.endY - rectangle.startY), sampleFlow);
                };
                const ClipmapGridRectangle newFlowRectangle =
                    ringCanOverlapFlow
                        ? computeClippedFlowFootprintGridRectangle(activeFlow->centerDirectionUnit,
                                                                   activeFlow->halfExtentMeters,
                                                                   activeFlow->cellSpacingMeters, explorer,
                                                                   radiusMeters, ring, spacingMeters, retainedRegion)
                        : ClipmapGridRectangle{};
                if (!newFlowRectangle.empty()) {
                    enqueueRectangle(newFlowRectangle, true);
                }
                if (flowOverlayInvalidated && hadPreviousFlowFootprint) {
                    const ClipmapGridRectangle oldFlowRectangle = computeClippedFlowFootprintGridRectangle(
                        previousFlowCenterDirection, previousFlowHalfExtentMeters, previousFlowCellSpacingMeters,
                        explorer, radiusMeters, ring, spacingMeters, retainedRegion);
                    forEachDisjointClipmapRectangleDifference(oldFlowRectangle, newFlowRectangle,
                                                              [&](const ClipmapGridRectangle& piece) {
                                                                  enqueueRectangle(piece, ringCanOverlapFlow);
                                                              });
                }
            }
        }
    }

    if (tracking.staggeredRingResetActive && staggeredTargetRing == 0U && rings[0U].initialized) {
        tracking.staggeredRingResetActive = false;
    }
    if (!tasks.empty()) {
        bakeSurfaceClipmapGridRegions(tasks, rings, relief, planetary, activeFlow, activeLiveBolides,
                                      activeLiveSeismicEdits, explorer, radiusMeters, workQueue);
    }
    result.uniforms = buildSurfaceClipmapUniforms(rings);
    return result;
}

} // namespace derivean::render::world
