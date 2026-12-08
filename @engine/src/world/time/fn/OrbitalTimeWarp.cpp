#include "world/time/fn/OrbitalTimeWarp.hpp"

#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/CancelOrbitalTimeWarp.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::world {

void cancelOrbitalTimeWarp(SimulationWorldState& worldState) noexcept {
    worldState.orbitalTimeJump.reset();
}

void queueOrbitalTimeWarpDuration(SimulationWorldState& worldState, double durationSeconds) noexcept {
    if (!std::isfinite(durationSeconds) || durationSeconds <= 0.0 || worldState.orbitalTimeJump) {
        return;
    }
    const auto startClock = readWorldSimulationClock(worldState);
    const auto targetClock = simulation::time::advanceSimulationClock(startClock, durationSeconds);
    if (std::isfinite(simulation::time::toTotalSeconds(targetClock)) &&
        simulation::time::compareSimulationClocks(targetClock, startClock) > 0) {
        switchActiveViewMode(worldState, camera::ViewMode::OrbitalGlobe);
        worldState.orbitalTimeJump = OrbitalTimeJump{startClock, targetClock};
    }
}

void stopOrbitalTimeJump(SimulationWorldState& worldState) noexcept {
    cancelOrbitalTimeWarp(worldState);
    worldState.isSimulationPaused = true;
    worldState.pendingSingleStepCount = 0U;
}

double remainingOrbitalTimeJumpSeconds(const SimulationWorldState& worldState) noexcept {
    if (!worldState.orbitalTimeJump) {
        return 0.0;
    }
    return simulation::time::computeSimulationClockDifferenceSeconds(
        worldState.orbitalTimeJump->targetClock, readWorldSimulationClock(worldState)
    );
}

bool hasActiveOrbitalTimeWarpWork(const SimulationWorldState& worldState) noexcept {
    return worldState.activeViewMode == camera::ViewMode::OrbitalGlobe && worldState.orbitalTimeJump.has_value();
}

} // namespace derivean::engine::world
