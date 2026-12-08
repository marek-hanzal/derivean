#pragma once

namespace derivean::engine::world {

struct SimulationWorldState;

void queueOrbitalTimeWarpDuration(SimulationWorldState& worldState, double durationSeconds) noexcept;
void stopOrbitalTimeJump(SimulationWorldState& worldState) noexcept;
double remainingOrbitalTimeJumpSeconds(const SimulationWorldState& worldState) noexcept;
bool hasActiveOrbitalTimeWarpWork(const SimulationWorldState& worldState) noexcept;

} // namespace derivean::engine::world
