#include "time-jump/fn/ApplyDirectTimeJump.hpp"

#include "world/time/fn/WorldSimulationClock.hpp"

namespace derivean::engine::world {

void applyDirectTimeJump(SimulationWorldState& worldState) noexcept {
    if (worldState.orbitalTimeJump) {
        setWorldSimulationClock(worldState, worldState.orbitalTimeJump->targetClock);
        worldState.orbitalTimeJump.reset();
        ++worldState.completedSimulationSteps;
    }
}

} // namespace derivean::engine::world
