#pragma once

#include "world/type/SimulationWorldState.hpp"
#include "time/type/SimulationClock.hpp"

namespace derivean::engine::world {

// High-precision split simulation clock helpers keeping elapsedSimulationClock authoritative and
// synchronized with the mirrored elapsedSimulationSeconds scalar (#132).
simulation::time::SimulationClock readWorldSimulationClock(const SimulationWorldState& worldState) noexcept;
simulation::time::SimulationClock resolveWorldSimulationClock(SimulationWorldState& worldState) noexcept;
void setWorldSimulationClock(
    SimulationWorldState& worldState,
    const simulation::time::SimulationClock& simulationClock
) noexcept;
void setWorldSimulationClockSeconds(
    SimulationWorldState& worldState,
    double epochSeconds,
    double localSeconds = 0.0
) noexcept;
simulation::time::SimulationClock advanceWorldSimulationClock(
    SimulationWorldState& worldState,
    double deltaSeconds
) noexcept;

// Computes the authoritative 1:1 physical simulation step delta for this frame (0.0 when paused).
double consumeFrameSimulationDeltaSeconds(
    SimulationWorldState& worldState,
    double frameDeltaSeconds
) noexcept;

// Record elapsed live time independently of frame submission. The submission snapshot protects the debit.
inline constexpr double kCanonicalMicroStepSeconds = 1.0 / 60.0;
void accumulateLiveSimulationTime(SimulationWorldState& worldState, double wallDeltaSeconds) noexcept;
std::uint32_t consumeDeterministicMicroStepCount(
    SimulationWorldState& worldState,
    std::uint32_t maximumStepsPerFrame = 4U
) noexcept;

} // namespace derivean::engine::world
