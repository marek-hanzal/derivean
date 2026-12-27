#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Rekeys all resident and archived tiles plus instantaneous seam discharges to nextMatterRevision while preserving
// resident shallow-water wave heights, momentum, emergent fissure melt, and accreted solid beds across Day-Time steps.
inline void rekeyPersistentSurfaceFlowStoreForDayTimeAdvance(
    PersistentSurfaceFlowStore& store, std::uint64_t nextMatterRevision,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& nextEpochTimestamp,
    const simulation::time::SimulationClock& nextBaseClock, double rebasedSessionElapsedSeconds) {
    const double safeRebasedSeconds =
        (std::isfinite(rebasedSessionElapsedSeconds) && rebasedSessionElapsedSeconds > 0.0)
            ? rebasedSessionElapsedSeconds
            : 0.0;
    const std::uint64_t rebasedSubsteps = computeCanonicalSurfaceFlowSubstepCount(safeRebasedSeconds);
    const simulation::time::SimulationClock rebasedClock =
        simulation::time::advanceSimulationClock(nextBaseClock, safeRebasedSeconds);

    store.sourceMatterRevision = nextMatterRevision;
    store.hasEpochClock = true;
    store.lastEpochTimestamp = nextEpochTimestamp;
    store.lastEpochTimeMode = simulation::time::TimeMode::DayTime;
    store.sessionElapsedSeconds = safeRebasedSeconds;
    store.completedCanonicalSubsteps = rebasedSubsteps;
    if (store.activeTileKey) {
        store.activeTileKey->sourceMatterRevision = nextMatterRevision;
    }

    store.cachedCoupledDomainLayout = {};
    store.cachedCoupledDomainGraph = {};
    store.coupledStateBufferResident = false;
    store.residentCoupledTilePointers.clear();
    store.residentCoupledTileDigests.clear();
    store.residentCoupledTileSubsteps.clear();
    store.residentCoupledTileElapsedSeconds.clear();

    std::map<WorldSurfaceFlowTileKey, PersistentSurfaceFlowTileEntry> rekeyedTiles;
    for (auto& [oldKey, entry] : store.tiles) {
        WorldSurfaceFlowTileKey updatedKey = oldKey;
        updatedKey.sourceMatterRevision = nextMatterRevision;
        entry.patch.tileKey = updatedKey;
        entry.patch.sourceMatterRevision = nextMatterRevision;
        entry.patch.completedCanonicalSubsteps = rebasedSubsteps;
        entry.patch.localElapsedSeconds = safeRebasedSeconds;
        entry.patch.lastSimulationClock = rebasedClock;
        entry.patch.neighborhoodGatherTable = {};
        entry.patch.snapshot.reset();
        markCommittedTileStateDigest(entry.patch);
        rekeyedTiles.emplace(updatedKey, std::move(entry));
    }
    store.tiles.swap(rekeyedTiles);

    std::map<WorldSurfaceFlowTileKey, ArchivedSurfaceFlowTileState> rekeyedArchivedTiles;
    for (auto& [oldKey, archived] : store.archivedTiles) {
        WorldSurfaceFlowTileKey updatedKey = oldKey;
        updatedKey.sourceMatterRevision = nextMatterRevision;
        archived.tileKey = updatedKey;
        archived.completedCanonicalSubsteps = rebasedSubsteps;
        archived.localElapsedSeconds = safeRebasedSeconds;
        archived.lastSimulationClock = rebasedClock;
        archived.seamLastPhysicallyAppliedSubsteps.clear();
        rekeyedArchivedTiles.emplace(updatedKey, std::move(archived));
    }
    store.archivedTiles.swap(rekeyedArchivedTiles);

    std::map<WorldSurfaceFlowSeamKey, std::vector<double>> rekeyedDischarges;
    for (auto& [oldSeamKey, discharges] : store.seamEdgeDischargesSquareMetersPerSecond) {
        WorldSurfaceFlowSeamKey updatedSeamKey = oldSeamKey;
        updatedSeamKey.firstTileKey.sourceMatterRevision = nextMatterRevision;
        updatedSeamKey.secondTileKey.sourceMatterRevision = nextMatterRevision;
        rekeyedDischarges.emplace(updatedSeamKey, std::move(discharges));
    }
    store.seamEdgeDischargesSquareMetersPerSecond.swap(rekeyedDischarges);

    store.seamFluxHistories.clear();
    store.seamConsumerCursors.clear();
    store.seamLastPhysicallyAppliedSubsteps.clear();
    store.deferredOuterSeamKeys.clear();
    store.seamFirstMandatorySubsteps.clear();
    store.seamPendingReceiverMasks.clear();
    store.tileLastKnownCompletedSubsteps.clear();
    for (const auto& [tileKey, entry] : store.tiles) {
        store.tileLastKnownCompletedSubsteps.emplace(tileKey, entry.patch.completedCanonicalSubsteps);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
