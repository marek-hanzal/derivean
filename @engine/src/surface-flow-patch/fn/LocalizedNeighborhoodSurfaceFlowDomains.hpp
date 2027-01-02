#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/FixedSynchronizedWetDomainGroupList.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Acquires/restores all tiles of a canonical 3 x 3 domain and catches its active tiles up to targetSubsteps.
[[nodiscard]] std::expected<std::vector<LocalSurfaceFlowPatch*>, std::string>
acquireAndCatchUpCanonicalSurfaceFlowDomain(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    const WorldSurfaceFlowTileKey& representativeTileKey, const WorldSurfaceFlowTileKey& overlayOwnerTileKey,
    const simulation::time::SimulationClock& baseClock, double radiusMeters, std::uint64_t targetSubsteps,
    double effectiveSessionSeconds, std::uint64_t accessStamp, core::WorkQueue* workQueue, bool& newlyInsertedInOut);

// Attaches an adjacent localized lake's 3 x 3 neighborhood flow onto a selected dry tile (or marks it dry if none).
[[nodiscard]] std::expected<LocalSurfaceFlowPatch*, std::string> selectDryTileNeighborhoodSurfaceFlow(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    const WorldSurfaceFlowTileKey& selectedKey, const simulation::time::SimulationClock& baseClock, double radiusMeters,
    std::uint64_t targetSubsteps, double effectiveSessionSeconds, std::uint64_t accessStamp, bool newlyInserted,
    core::WorkQueue* workQueue);

// Resolves the canonical substep start clock and effective clock scale so variable frame rates (e.g. 60 Hz, 144 Hz)
// and speed transitions (including 30x/600x -> 1x and tile catch-up) align tidal forcing exactly to the canonical
// substep astronomical boundary clock without overshoot or phase lag.
[[nodiscard]] simulation::time::SimulationClock resolveSynchronizedSubstepAstronomicalClock(
    const simulation::time::SimulationClock& tileLastClock,
    const simulation::time::SimulationClock& canonicalBoundaryAstronomicalClock, double canonicalDeltaSeconds,
    double nominalAstronomicalClockScale, double& effectiveAstronomicalClockScaleOut) noexcept;

// Advances all synchronized wet canonical domains overlapping a localized fluid patch's 3 x 3 Moore neighborhood.
[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string>
stepLocalizedNeighborhoodWetSurfaceFlowDomains(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch,
    const FixedSynchronizedWetDomainGroupList& wetDomainGroups, std::uint64_t targetSubsteps,
    core::WorkQueue* workQueue, const simulation::time::SimulationClock* astronomicalBoundaryClockOverride = nullptr,
    double astronomicalClockScale = 1.0);

// Partitions active tiles by canonical domain identity and steps each domain group deterministically in sorted order.
[[nodiscard]] std::expected<const LocalSurfaceFlowPatch*, std::string> advanceActiveTilesGroupedByCanonicalDomain(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> activeTiles, double fallbackRadiusMeters,
    std::uint64_t targetSubsteps, core::WorkQueue* workQueue);

} // namespace derivean::engine::surfaceFlowPatch
