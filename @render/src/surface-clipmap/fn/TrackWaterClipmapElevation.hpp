#pragma once

#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <mutex>

namespace derivean::render::world::detail {

inline constexpr double waterClipmapElevationShiftThresholdMeters = 1.0;

struct WaterClipmapElevationTrackerEntry {
    const SurfaceClipmapTrackingState* trackingAddress = nullptr;
    engine::surfaceExplorer::SurfaceFlowFluidKind lastFluidKind = engine::surfaceExplorer::SurfaceFlowFluidKind::Magma;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double peakWaveHeightMeters = 0.0;
    bool initialized = false;
};

// Water patches carry zero blackbody thermal emission; skip per-tick Ring 0/1 clipmap flow rebuilds while water
// elevation stays within 1.0 m of the last clipmap bake (preserving immediate updates for floods, tsunamis, and lava).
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

} // namespace derivean::render::world::detail
