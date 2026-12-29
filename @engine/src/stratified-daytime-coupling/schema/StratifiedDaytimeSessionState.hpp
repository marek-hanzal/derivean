#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-daytime-coupling/schema/RecordedDaytimeQuantumEntry.hpp"
#include "stratified-daytime-coupling/schema/StratifiedEventTileApplicationKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <array>
#include <cstdint>
#include <deque>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Persistent DayTime session state tracking the authoritative physical quantum clock, bounded forcing/hazard
// log for route-independent tile catch-up, per-event tile application idempotence, and per-patch dissolved
// reactive solutes across consecutive live surface ticks within one geological epoch.
struct StratifiedDaytimeSessionState {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    liveSurfaceTime::ExactLiveSurfaceTimestamp lastSourceTimestamp{};
    simulation::time::TimeMode lastSourceTimeMode = simulation::time::TimeMode::DeepTime;
    bool hasSourceTimestamp = false;
    double sessionElapsedPhysicalSeconds = 0.0;
    double quantumAccumulatorSeconds = 0.0;
    std::uint64_t completedCanonicalQuantumCount = 0U;
    std::vector<RecordedBolideCraterHazardEvent> recordedBolideCraters{};
    std::unordered_set<std::uint64_t> recordedBolideCraterIdentifiers{};
    std::deque<RecordedDaytimeQuantumEntry> recordedQuanta{};
    std::unordered_set<StratifiedEventTileApplicationKey, StratifiedEventTileApplicationKeyHash>
        appliedBolideCraterEvents{};
    std::unordered_map<StratifiedEventTileApplicationKey, double, StratifiedEventTileApplicationKeyHash>
        appliedSeismicWavePeakAccelerations{};
    std::map<surfaceFlowPatch::WorldSurfaceFlowTileKey,
             std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>>
        surfaceFlowDissolvedSolutesByTileKey{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
