#pragma once

#include "time/type/SimulationClock.hpp"

#include <cstdint>

namespace derivean::render::simulation {

struct PlanetReadbackMetadata {
    derivean::simulation::time::SimulationClock elapsedClock{};
    std::uint64_t completedStepCount = 0ULL;
    double continuumStepDurationSeconds = 0.0;
    double atmosphereDynamicsSubstepDurationSeconds = 0.0;
    double observedPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
    bool includesAtmospherePeakWaveSpeedTelemetry = false;
    std::uint64_t generation = 0ULL;
};

} // namespace derivean::render::simulation
