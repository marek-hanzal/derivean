#pragma once

#include "time/type/SimulationClock.hpp"

namespace derivean::engine::world {

struct OrbitalTimeJump {
    simulation::time::SimulationClock startClock;
    simulation::time::SimulationClock targetClock;
};

} // namespace derivean::engine::world
