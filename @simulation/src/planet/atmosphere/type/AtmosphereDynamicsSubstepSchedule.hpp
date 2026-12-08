#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

// Deterministic CFL substep decomposition for 2-layer SCVT planetary atmosphere dynamics (#384).
struct AtmosphereDynamicsSubstepSchedule {
    std::uint32_t substepCount = 0U;
    double substepDeltaSeconds = 0.0;
    double maximumSafeSubstepSeconds = 0.0;
    double characteristicWaveSpeedMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::planet
