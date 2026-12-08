#pragma once

#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::world {

// Queues visible frame-budgeted orbital evolution (switches to OrbitalGlobe if invoked on the surface).
void queueOrbitalTimeWarpDuration(SimulationWorldState& worldState, double durationSeconds) noexcept;
void setOrbitalWarpRate(SimulationWorldState& worldState, double rateSecondsPerRealSecond) noexcept;
// Finds the next canonical quantum, accounting for continuous work held by Pause.
double computeReadyOrbitalWarpStepSeconds(
    const SimulationWorldState& worldState,
    double pendingWarpSeconds,
    double pendingContinuousWarpSeconds,
    bool isPendingWarpGeological
) noexcept;

// Reports active continuous playback or a queued quantum that can run now.
bool hasActiveOrbitalTimeWarpWork(const SimulationWorldState& worldState) noexcept;

} // namespace derivean::engine::world
