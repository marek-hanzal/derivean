#pragma once

#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mutex>

namespace derivean::render::world::detail {

inline constexpr double waterClipmapElevationShiftThresholdMeters = 1.5;

struct ClipmapLiveLedgerChanges {
    bool bolideLedgerChanged = false;
    bool bolideThermalChanged = false;
    bool seismicLedgerChanged = false;
    bool seismicThermalChanged = false;

    [[nodiscard]] bool anyLedgerChanged() const noexcept {
        return bolideLedgerChanged || seismicLedgerChanged;
    }
};

// Diffs active live bolide and live seismic ledger/thermal bucket revisions against clipmap tracking state and updates
// the stored revisions atomically.
[[nodiscard]] inline ClipmapLiveLedgerChanges evaluateAndRecordClipmapLiveLedgerChanges(
    SurfaceClipmapTrackingState& tracking, const engine::surfaceBolides::LiveBolideCraterLedger* activeLiveBolides,
    const engine::seismicMechanics::LiveSeismicLedger* activeLiveSeismicEdits) noexcept {
    ClipmapLiveLedgerChanges changes{};

    const bool liveBolidePresenceChanged = tracking.hadActiveLiveBolides != (activeLiveBolides != nullptr);
    const std::uint64_t currentLiveBolideLedgerRevision =
        activeLiveBolides != nullptr ? activeLiveBolides->ledgerRevision : 0U;
    const std::uint64_t currentLiveBolideThermalRevision =
        activeLiveBolides != nullptr ? activeLiveBolides->thermalBucketRevision : 0U;
    changes.bolideLedgerChanged =
        liveBolidePresenceChanged ||
        (activeLiveBolides != nullptr && currentLiveBolideLedgerRevision != tracking.lastLiveBolideLedgerRevision);
    changes.bolideThermalChanged =
        activeLiveBolides != nullptr && currentLiveBolideThermalRevision != tracking.lastLiveBolideThermalRevision;
    tracking.hadActiveLiveBolides = (activeLiveBolides != nullptr);
    tracking.lastLiveBolideLedgerRevision = currentLiveBolideLedgerRevision;
    tracking.lastLiveBolideThermalRevision = currentLiveBolideThermalRevision;

    const bool liveSeismicPresenceChanged = tracking.hadActiveLiveSeismicEdits != (activeLiveSeismicEdits != nullptr);
    const std::uint64_t currentLiveSeismicLedgerRevision =
        activeLiveSeismicEdits != nullptr ? activeLiveSeismicEdits->ledgerRevision : 0U;
    const std::uint64_t currentLiveSeismicThermalRevision =
        activeLiveSeismicEdits != nullptr ? activeLiveSeismicEdits->thermalBucketRevision : 0U;
    changes.seismicLedgerChanged =
        liveSeismicPresenceChanged || (activeLiveSeismicEdits != nullptr &&
                                       currentLiveSeismicLedgerRevision != tracking.lastLiveSeismicLedgerRevision);
    changes.seismicThermalChanged = activeLiveSeismicEdits != nullptr &&
                                    currentLiveSeismicThermalRevision != tracking.lastLiveSeismicThermalRevision;
    tracking.hadActiveLiveSeismicEdits = (activeLiveSeismicEdits != nullptr);
    tracking.lastLiveSeismicLedgerRevision = currentLiveSeismicLedgerRevision;
    tracking.lastLiveSeismicThermalRevision = currentLiveSeismicThermalRevision;

    return changes;
}

struct WaterClipmapElevationTrackerEntry {
    const SurfaceClipmapTrackingState* trackingAddress = nullptr;
    engine::surfaceExplorer::SurfaceFlowFluidKind lastFluidKind = engine::surfaceExplorer::SurfaceFlowFluidKind::Magma;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double peakWaveHeightMeters = 0.0;
    bool initialized = false;
};

[[nodiscard]] inline bool evaluateWaterClipmapElevationRefresh(
    const SurfaceClipmapTrackingState& tracking, const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeFlow,
    bool resetRequired, bool& fluidKindChangedOut) noexcept {
    static std::mutex trackerMutex;
    static std::array<WaterClipmapElevationTrackerEntry, 16U> entries{};
    static std::size_t nextEvictionSlot = 0U;

    const std::scoped_lock lock(trackerMutex);
    WaterClipmapElevationTrackerEntry* slot = nullptr;
    for (auto& entry : entries) {
        if (entry.trackingAddress == &tracking) {
            slot = &entry;
            break;
        }
    }
    if (slot == nullptr) {
        for (auto& entry : entries) {
            if (entry.trackingAddress == nullptr) {
                slot = &entry;
                break;
            }
        }
        if (slot == nullptr) {
            slot = &entries[nextEvictionSlot];
            nextEvictionSlot = (nextEvictionSlot + 1U) % entries.size();
        }
        *slot = WaterClipmapElevationTrackerEntry{.trackingAddress = &tracking};
    }

    fluidKindChangedOut = false;
    if (activeFlow == nullptr) {
        slot->initialized = false;
        return false;
    }
    if (slot->initialized && slot->lastFluidKind != activeFlow->fluidKind) {
        fluidKindChangedOut = true;
    }
    const bool recordAndRefresh = resetRequired || fluidKindChangedOut || !slot->initialized ||
                                  activeFlow->fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water ||
                                  std::abs(activeFlow->minimumElevationMeters - slot->minimumElevationMeters) >=
                                      waterClipmapElevationShiftThresholdMeters ||
                                  std::abs(activeFlow->maximumElevationMeters - slot->maximumElevationMeters) >=
                                      waterClipmapElevationShiftThresholdMeters ||
                                  std::abs(activeFlow->peakWaveHeightMeters - slot->peakWaveHeightMeters) >=
                                      waterClipmapElevationShiftThresholdMeters;
    if (recordAndRefresh) {
        slot->lastFluidKind = activeFlow->fluidKind;
        slot->minimumElevationMeters = activeFlow->minimumElevationMeters;
        slot->maximumElevationMeters = activeFlow->maximumElevationMeters;
        slot->peakWaveHeightMeters = activeFlow->peakWaveHeightMeters;
        slot->initialized = true;
    }
    return recordAndRefresh;
}

[[nodiscard]] inline std::uint32_t resolveStaggeredClipmapTargetRing(
    const std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings,
    SurfaceClipmapTrackingState& tracking) noexcept {
    if (!tracking.staggeredRingResetActive) {
        return surfaceClipmapRingCount;
    }
    for (std::uint32_t ringCursor = surfaceClipmapRingCount; ringCursor > 0U; --ringCursor) {
        if (!rings[ringCursor - 1U].initialized) {
            return ringCursor - 1U;
        }
    }
    tracking.staggeredRingResetActive = false;
    return surfaceClipmapRingCount;
}

struct ClipmapFlowRefreshPolicy {
    bool flowOverlayInvalidated = false;
    bool flowPatchRevisionChanged = false;
};

[[nodiscard]] inline ClipmapFlowRefreshPolicy resolveClipmapFlowRefreshPolicy(
    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings, SurfaceClipmapTrackingState& tracking,
    const SurfaceChunkCacheIdentity& currentBaseIdentity, double currentAmbientSkinKelvin,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeFlow, bool baseChanged, bool ambientSkinShifted,
    bool activeFlowPresenceChanged, bool flowAnchorChanged, bool flowPatchRevisionChanged,
    bool liveSurfaceEditLedgerChanged, bool allowStaggeredReanchorReset, bool isReanchorBaseShift) noexcept {
    const bool isWaterFlow =
        activeFlow != nullptr && activeFlow->fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Water;
    const bool fullResetRequired = baseChanged || ambientSkinShifted;
    bool flowFluidKindChanged = false;
    const bool flowElevationRequiresClipmapRefresh =
        evaluateWaterClipmapElevationRefresh(tracking, activeFlow,
                                             fullResetRequired || activeFlowPresenceChanged ||
                                                 (!isWaterFlow && flowAnchorChanged) || liveSurfaceEditLedgerChanged,
                                             flowFluidKindChanged);
    if (fullResetRequired) {
        tracking.baseIdentity = currentBaseIdentity;
        tracking.hasBaseIdentity = true;
        tracking.lastBakedAmbientSkinTemperatureKelvin = currentAmbientSkinKelvin;
        for (auto& ring : rings) {
            ring.initialized = false;
        }
        tracking.staggeredRingResetActive = allowStaggeredReanchorReset && isReanchorBaseShift;
    }
    tracking.hadActiveFlow = (activeFlow != nullptr);
    return ClipmapFlowRefreshPolicy{
        .flowOverlayInvalidated = activeFlowPresenceChanged || flowFluidKindChanged ||
                                  (flowAnchorChanged && (!isWaterFlow || flowElevationRequiresClipmapRefresh)),
        .flowPatchRevisionChanged =
            (isWaterFlow && !flowElevationRequiresClipmapRefresh) ? false : flowPatchRevisionChanged,
    };
}

} // namespace derivean::render::world::detail
