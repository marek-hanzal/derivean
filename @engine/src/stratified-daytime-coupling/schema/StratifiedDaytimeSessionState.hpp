#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-daytime-coupling/schema/StratifiedEventTileApplicationKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <array>
#include <cstdint>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Persistent DayTime session state tracking per-event tile application idempotence and per-patch dissolved
// reactive solutes across consecutive live surface ticks within one geological epoch.
struct StratifiedDaytimeSessionState {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    liveSurfaceTime::ExactLiveSurfaceTimestamp lastSourceTimestamp{};
    simulation::time::TimeMode lastSourceTimeMode = simulation::time::TimeMode::DeepTime;
    bool hasSourceTimestamp = false;
    std::unordered_set<StratifiedEventTileApplicationKey, StratifiedEventTileApplicationKeyHash>
        appliedBolideCraterEvents{};
    std::unordered_map<StratifiedEventTileApplicationKey, double, StratifiedEventTileApplicationKeyHash>
        appliedSeismicWavePeakAccelerations{};
    std::map<surfaceFlowPatch::WorldSurfaceFlowTileKey,
             std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>>
        surfaceFlowDissolvedSolutesByTileKey{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
