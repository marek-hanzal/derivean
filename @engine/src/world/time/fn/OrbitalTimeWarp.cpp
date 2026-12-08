#include "world/time/fn/CancelOrbitalTimeWarp.hpp"

#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>

namespace derivean::engine::world {

void cancelOrbitalTimeWarp(SimulationWorldState& worldState) noexcept {
    worldState.orbitalWarpRateSecondsPerRealSecond = 0.0;
    worldState.pendingOrbitalWarpSeconds = 0.0;
    worldState.pendingContinuousOrbitalWarpSeconds = 0.0;
    worldState.isPendingOrbitalWarpGeological = false;
}

void queueOrbitalTimeWarpDuration(SimulationWorldState& worldState, double durationSeconds) noexcept {
    if (durationSeconds <= 0.0) {
        return;
    }
    worldState.activeViewMode = camera::ViewMode::OrbitalGlobe;
    if (simulation::astronomy::isGeologicalWarpDurationSeconds(durationSeconds)) {
        worldState.isPendingOrbitalWarpGeological = true;
    }
    worldState.pendingOrbitalWarpSeconds += durationSeconds;
}

void setOrbitalWarpRate(SimulationWorldState& worldState, double rateSecondsPerRealSecond) noexcept {
    const double clampedRate = std::max(0.0, rateSecondsPerRealSecond);
    worldState.orbitalWarpRateSecondsPerRealSecond = clampedRate;
    if (clampedRate > 0.0) {
        worldState.activeViewMode = camera::ViewMode::OrbitalGlobe;
        worldState.isSimulationPaused = false;
        if (worldState.pendingOrbitalWarpSeconds <= 1.0e-9) {
            worldState.isPendingOrbitalWarpGeological = false;
        } else if (simulation::astronomy::isGeologicalWarpDurationSeconds(clampedRate)) {
            worldState.isPendingOrbitalWarpGeological = true;
        }
    } else {
        // Returning explicitly to live 1x clears queued warp work and held sub-quantum credit (#97).
        worldState.pendingOrbitalWarpSeconds = 0.0;
        worldState.pendingContinuousOrbitalWarpSeconds = 0.0;
        worldState.isPendingOrbitalWarpGeological = false;
    }
}

double computeReadyOrbitalWarpStepSeconds(
    const SimulationWorldState& worldState,
    double pendingWarpSeconds,
    double pendingContinuousWarpSeconds,
    bool isPendingWarpGeological
) noexcept {
    const auto& configuration = worldState.planetConfiguration.astronomyConfiguration;
    const auto clock = readWorldSimulationClock(worldState);
    const double warpRate = worldState.orbitalWarpRateSecondsPerRealSecond;
    if (worldState.isSimulationPaused && pendingContinuousWarpSeconds > 0.0 &&
        simulation::astronomy::computeCanonicalOrbitalWarpStepQuantumSeconds(
            configuration, clock, pendingContinuousWarpSeconds, warpRate, isPendingWarpGeological
        ) > 0.0) {
        // A whole continuous quantum is paused work. A held fraction may still complete an explicit jump (#97).
        pendingWarpSeconds -= pendingContinuousWarpSeconds;
    }
    return simulation::astronomy::computeCanonicalOrbitalWarpStepQuantumSeconds(
        configuration, clock, pendingWarpSeconds, warpRate, isPendingWarpGeological
    );
}

bool hasActiveOrbitalTimeWarpWork(const SimulationWorldState& worldState) noexcept {
    if (worldState.activeViewMode != camera::ViewMode::OrbitalGlobe) {
        return false;
    }
    if (!worldState.isSimulationPaused && worldState.orbitalWarpRateSecondsPerRealSecond > 0.0) {
        return true;
    }
    return worldState.pendingOrbitalWarpSeconds > 1.0e-9 &&
        computeReadyOrbitalWarpStepSeconds(
            worldState,
            worldState.pendingOrbitalWarpSeconds,
            worldState.pendingContinuousOrbitalWarpSeconds,
            worldState.isPendingOrbitalWarpGeological
        ) > 0.0;
}

} // namespace derivean::engine::world
