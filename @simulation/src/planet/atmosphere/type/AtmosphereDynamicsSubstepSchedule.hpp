#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

// Deterministic CFL substep decomposition for 2-layer SCVT planetary atmosphere dynamics (#384).
// Never stretches substepDeltaSeconds above maximumSafeSubstepSeconds when the single-dispatch
// substep budget is reached; remainingDurationSeconds explicitly carries unscheduled time.
struct AtmosphereDynamicsSubstepSchedule {
    std::uint32_t substepCount = 0U;
    std::uint32_t totalRequiredSubstepCount = 0U;
    double substepDeltaSeconds = 0.0;
    double scheduledDurationSeconds = 0.0;
    double remainingDurationSeconds = 0.0;
    double maximumSafeSubstepSeconds = 0.0;
    double characteristicWaveSpeedMetersPerSecond = 0.0;
    bool exceedsSingleDispatchBudget = false;
};

} // namespace derivean::simulation::planet
