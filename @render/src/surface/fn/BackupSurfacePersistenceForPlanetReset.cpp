#include "surface/fn/BackupSurfacePersistenceForPlanetReset.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <utility>

namespace derivean::render::simulation {

PlanetResetPersistenceBackup capturePlanetResetPersistenceBackup(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) noexcept {
    discardPendingAsyncSurfaceCacheCapture(resources, persistence);
    PlanetResetPersistenceBackup persistenceBackup{};
    persistenceBackup.isValid = true;
    const auto currentPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.currentPlanetState.elapsedSimulationClock,
        worldState.currentPlanetState.elapsedTimeSeconds
    );
    const auto initialPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.initialPlanetState.elapsedSimulationClock,
        worldState.initialPlanetState.elapsedTimeSeconds
    );
    const bool currentPlanetDiffersFromInitial =
        !derivean::simulation::time::areSimulationClocksEqual(currentPlanetClock, initialPlanetClock) ||
        (worldState.currentPlanetState.completedStepCount != worldState.initialPlanetState.completedStepCount);
    if (currentPlanetDiffersFromInitial) {
        persistenceBackup.hasSavedCurrentPlanetState = true;
        persistenceBackup.savedCurrentPlanetState = std::move(worldState.currentPlanetState);
    }
    persistenceBackup.committedSimulationEvents = std::move(persistence.committedSimulationEvents);
    persistenceBackup.cachedOrbitalMacroEpoch = persistence.cachedOrbitalMacroEpoch;
    persistenceBackup.activeSurfaceBufferMacroEpoch = persistence.activeSurfaceBufferMacroEpoch;
    persistenceBackup.activePlanetSnapshotEpoch = persistence.activePlanetSnapshotEpoch;
    persistenceBackup.lastCapturedPlanetCompletedStepCount = persistence.lastCapturedPlanetCompletedStepCount;
    persistenceBackup.hasCapturedPlanetSynchronizedClock = persistence.hasCapturedPlanetSynchronizedClock;
    persistenceBackup.lastCapturedPlanetSynchronizedClock = persistence.lastCapturedPlanetSynchronizedClock;
    persistenceBackup.lastCapturedPlanetSynchronizedTimeSeconds = persistence.lastCapturedPlanetSyncedTimeSeconds;
    persistenceBackup.recordedPlanetCellSnapshots = std::move(persistence.recordedPlanetCellSnapshots);
    persistenceBackup.surfaceRegionCache = std::move(persistence.surfaceRegionCache);
    persistenceBackup.visitedRegionHistories = std::move(persistence.visitedRegionHistories);
    persistenceBackup.persistentModifiedSites = std::move(persistence.persistentModifiedSites);
    persistenceBackup.nextLocalModificationIdentifier = persistence.nextLocalModificationIdentifier;
    persistenceBackup.activeRegionHistory = std::move(persistence.activeRegionHistory);
    return persistenceBackup;
}

void restorePlanetResetPersistenceBackup(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* targetWorldState
) noexcept {
    PlanetResetPersistenceBackup& persistenceBackup = persistence.pendingPlanetResetPersistenceBackup;
    if (!persistenceBackup.isValid) {
        return;
    }
    if (targetWorldState != nullptr && persistenceBackup.hasSavedCurrentPlanetState) {
        targetWorldState->currentPlanetState = std::move(persistenceBackup.savedCurrentPlanetState);
    }
    persistence.committedSimulationEvents = std::move(persistenceBackup.committedSimulationEvents);
    persistence.cachedOrbitalMacroEpoch = persistenceBackup.cachedOrbitalMacroEpoch;
    persistence.activeSurfaceBufferMacroEpoch = persistenceBackup.activeSurfaceBufferMacroEpoch;
    persistence.activePlanetSnapshotEpoch = persistenceBackup.activePlanetSnapshotEpoch;
    persistence.lastCapturedPlanetCompletedStepCount = persistenceBackup.lastCapturedPlanetCompletedStepCount;
    persistence.hasCapturedPlanetSynchronizedClock = persistenceBackup.hasCapturedPlanetSynchronizedClock;
    persistence.lastCapturedPlanetSynchronizedClock = persistenceBackup.lastCapturedPlanetSynchronizedClock;
    persistence.lastCapturedPlanetSyncedTimeSeconds = persistenceBackup.lastCapturedPlanetSynchronizedTimeSeconds;
    persistence.recordedPlanetCellSnapshots = std::move(persistenceBackup.recordedPlanetCellSnapshots);
    persistence.surfaceRegionCache = std::move(persistenceBackup.surfaceRegionCache);
    persistence.visitedRegionHistories = std::move(persistenceBackup.visitedRegionHistories);
    persistence.persistentModifiedSites = std::move(persistenceBackup.persistentModifiedSites);
    persistence.nextLocalModificationIdentifier = persistenceBackup.nextLocalModificationIdentifier;
    persistence.activeRegionHistory = std::move(persistenceBackup.activeRegionHistory);
    persistenceBackup = PlanetResetPersistenceBackup{};
}

} // namespace derivean::render::simulation
