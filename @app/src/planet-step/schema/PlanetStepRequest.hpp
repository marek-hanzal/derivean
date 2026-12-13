#pragma once

#include "planet/schema/MaterialAction.hpp"
#include "planet/schema/PlanetState.hpp"

#include <cstddef>
#include <optional>

namespace derivean::application {

struct PlanetStepRequest {
    simulation::planet::PlanetState confirmed;
    simulation::time::SimulationClock target;
    // Only the first target is reserved. The worker may also prepare subsequent
    // live pulses already due, in order, until the generation boundary.
    double intervalSeconds = 0.0;
    std::size_t tickCount = 1;
    std::optional<simulation::planet::MaterialAction> action{};
    double volumeDepthMeters{};
};

} // namespace derivean::application
