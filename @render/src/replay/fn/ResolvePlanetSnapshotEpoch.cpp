#include "replay/fn/ResolvePlanetSnapshotEpoch.hpp"
#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::render::simulation {

std::uint64_t resolveCurrentPlanetSnapshotEpoch(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState
) noexcept {
    const auto synchronizedPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.lastSynchronizedPlanetClock, worldState.lastSyncedPlanetTimeSeconds
    );
    if (persistence.activePlanetSnapshotEpoch == 0ULL ||
        !persistence.hasCapturedPlanetSynchronizedClock ||
        worldState.currentPlanetState.completedStepCount != persistence.lastCapturedPlanetCompletedStepCount ||
        std::abs(derivean::simulation::time::computeSimulationClockDifferenceSeconds(
            synchronizedPlanetClock, persistence.lastCapturedPlanetSynchronizedClock
        )) > 1.0e-12) {
        persistence.activePlanetSnapshotEpoch += 1ULL;
        persistence.lastCapturedPlanetCompletedStepCount = worldState.currentPlanetState.completedStepCount;
        persistence.lastCapturedPlanetSynchronizedClock = synchronizedPlanetClock;
        persistence.lastCapturedPlanetSyncedTimeSeconds =
            derivean::simulation::time::toTotalSeconds(synchronizedPlanetClock);
        persistence.hasCapturedPlanetSynchronizedClock = true;
    }
    return persistence.activePlanetSnapshotEpoch;
}

} // namespace derivean::render::simulation
