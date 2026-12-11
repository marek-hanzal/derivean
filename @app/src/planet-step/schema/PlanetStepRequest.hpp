#pragma once

#include "planet/schema/PlanetState.hpp"

namespace derivean::application {

struct PlanetStepRequest {
    simulation::planet::PlanetState confirmed;
    simulation::time::SimulationClock target;
};

} // namespace derivean::application
