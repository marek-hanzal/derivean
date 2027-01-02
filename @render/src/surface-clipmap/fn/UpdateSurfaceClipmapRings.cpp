#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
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

// Computes per-ring overlap bitmasks between the 4 SurfaceLightingClipmap rings (half-extents 256 m .. 1,048 km) and
// the unified 9-ring ColumnContextClipmap directly from SparseSdfConstants, covering all baked inner texels (>= 1
// surface texel span) and 8-cell coarse-ring blend margins so staggered chart re-anchors refresh every dependent ring.
[[nodiscard]] constexpr std::array<std::uint32_t, surfaceClipmapRingCount>
computeOverlappingColumnContextRingMasks() noexcept {
    std::array<std::uint32_t, surfaceClipmapRingCount> masks{};
    constexpr double halfColumnClipmapCells = 0.5 * static_cast<double>(terrain::sparseSdf::sparseSdfClipmapRingSide);
    constexpr double coarseBlendInnerCells = halfColumnClipmapCells - 12.0;
    for (std::uint32_t surfaceRingIndex = 0U; surfaceRingIndex < surfaceClipmapRingCount; ++surfaceRingIndex) {
        const double surfaceTexelSpacingMeters = surfaceClipmapTexelSpacingsMeters[surfaceRingIndex];
        const double surfaceHalfExtentMeters =
            0.5 * static_cast<double>(surfaceClipmapResolution) * surfaceTexelSpacingMeters;
        const double minimumRelevantExtentMeters = (surfaceRingIndex == 0U) ? 0.0 : surfaceTexelSpacingMeters;
        std::uint32_t overlapMask = 0U;
        for (std::uint32_t columnRingIndex = 0U; columnRingIndex < terrain::sparseSdf::sparseSdfClipmapRingCount;
             ++columnRingIndex) {
            const double columnHalfExtentMeters =
                halfColumnClipmapCells *
                static_cast<double>(terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[columnRingIndex]);
            const double previousBlendInnerMeters =
                (columnRingIndex == 0U)
                    ? 0.0
                    : (coarseBlendInnerCells *
                       static_cast<double>(
                           terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[columnRingIndex - 1U]));
            const bool overlaps = (columnHalfExtentMeters >= minimumRelevantExtentMeters) &&
                                  (previousBlendInnerMeters <= surfaceHalfExtentMeters + surfaceTexelSpacingMeters);
            if (overlaps) {
                overlapMask |= (1U << columnRingIndex);
            }
        }
        masks[surfaceRingIndex] = overlapMask;
    }
    return masks;
}

constexpr std::array<std::uint32_t, surfaceClipmapRingCount> overlappingColumnContextRingMasks =
    computeOverlappingColumnContextRingMasks();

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
            result.dirtyRectangles[result.dirtyRectangleCount++] =
                SurfaceClipmapDirtyRectangle{ringIndex, 0U, 0U, surfaceClipmapResolution, surfaceClipmapResolution};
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
