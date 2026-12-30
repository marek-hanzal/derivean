#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-clipmap/fn/EvaluateClipmapLiveLedgerChanges.hpp"
#include "surface-clipmap/fn/SurfaceClipmapRegionMath.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

constexpr std::size_t texelsPerRing =
    static_cast<std::size_t>(surfaceClipmapResolution) * static_cast<std::size_t>(surfaceClipmapResolution);
constexpr double ambientSkinRefreshDeltaKelvin = 15.0;

// Maps each of the 4 SurfaceLightingClipmap rings (half-extents 256 m, 4 km, 65 km, 1,048 km) to overlapping bits
// in the unified 7-ring ColumnContextClipmap (half-extents 32 m, 192 m, 1 km, 6 km, 32 km, 262 km, 1,048 km).
constexpr std::array<std::uint32_t, surfaceClipmapRingCount> overlappingColumnContextRingMasks{
    (1U << 0U) | (1U << 1U) | (1U << 2U),
    (1U << 2U) | (1U << 3U),
    (1U << 4U) | (1U << 5U),
    (1U << 5U) | (1U << 6U),
};

} // namespace

SurfaceClipmapUpdateResult updateSurfaceClipmapRings(
    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings, SurfaceClipmapTrackingState& tracking,
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
    std::uint32_t dirtyColumnContextRingMask, bool hasAnyHighEmissionCells, bool allowStaggeredReanchorReset) {
    SurfaceClipmapUpdateResult result{};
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
    const bool staggerableBaseReset = baseChanged && !ambientSkinShifted;
    const detail::ClipmapFlowRefreshPolicy flowRefreshPolicy = detail::resolveClipmapFlowRefreshPolicy(
        rings, tracking, currentBaseIdentity, currentAmbientSkinKelvin, activeFlow, baseChanged, ambientSkinShifted,
        activeFlowPresenceChanged, flowAnchorChanged, flowPatchRevisionChanged, liveLedgerChanges.anyLedgerChanged(),
        allowStaggeredReanchorReset, staggerableBaseReset);
    const bool flowOverlayInvalidated = flowRefreshPolicy.flowOverlayInvalidated;
    flowPatchRevisionChanged = flowRefreshPolicy.flowPatchRevisionChanged;
    const std::uint32_t staggeredTargetRing = detail::resolveStaggeredClipmapTargetRing(rings, tracking);

    const double observerElevationMeters =
        hasActiveAbsoluteFlightElevation(explorer)
            ? (explorer.absoluteFlightElevationMeters - explorer.altitudeMeters)
            : readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
    const std::int64_t halfResolution = static_cast<std::int64_t>(surfaceClipmapResolution / 2U);

    for (std::uint32_t ringIndex = 0U; ringIndex < surfaceClipmapRingCount; ++ringIndex) {
        auto& ring = rings[ringIndex];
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
        const std::int64_t deltaX = targetOriginX - ring.originGridX;
        const std::int64_t deltaY = targetOriginY - ring.originGridY;
        const bool flowInvalidationRequiresRebuild =
            ringIndex <= 1U &&
            ((flowOverlayInvalidated &&
              ((activeFlowPresenceChanged && activeFlow == nullptr && !hadPreviousFlowFootprint) ||
               (hadPreviousFlowFootprint && glm::dot(previousFlowCenterDirection, explorer.up) <= 0.2) ||
               hadPreviousFlowFootprint)) ||
             (ringCanOverlapFlow && flowPatchRevisionChanged));
        const bool overlappingColumnClipmapChanged =
            (dirtyColumnContextRingMask & overlappingColumnContextRingMasks[ringIndex]) != 0U;
        const bool ringMoved = deltaX != 0 || deltaY != 0;
        const bool ringDirty = fullResetRequired || elevationRebaseRequired || liveLedgerChanges.anyLedgerChanged() ||
                               liveBolideThermalRefresh || liveSeismicThermalRefresh ||
                               flowInvalidationRequiresRebuild || overlappingColumnClipmapChanged || ringMoved;

        if (ringDirty) {
            ring.originGridX = targetOriginX;
            ring.originGridY = targetOriginY;
            if (elevationRebaseRequired || fullResetRequired) {
                ring.baseElevationMeters = observerElevationMeters;
            }
            ring.initialized = true;
            ring.hasEmission = hasAnyHighEmissionCells;
            result.dirtyRingMask |= (1U << ringIndex);
            result.highestDirtyRing = std::max(result.highestDirtyRing, ringIndex);
            result.dirtyRectangles.push_back({ringIndex, 0U, 0U, surfaceClipmapResolution, surfaceClipmapResolution});
            result.updatedTexelCount += texelsPerRing;
        } else {
            ring.hasEmission = hasAnyHighEmissionCells;
        }
    }

    if (tracking.staggeredRingResetActive && staggeredTargetRing == 0U && rings[0U].initialized) {
        tracking.staggeredRingResetActive = false;
    }
    result.uniforms = buildSurfaceClipmapUniforms(rings);
    return result;
}

} // namespace derivean::render::world
