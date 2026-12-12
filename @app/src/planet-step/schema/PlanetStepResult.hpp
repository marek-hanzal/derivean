#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "planet/schema/PlanetState.hpp"

#include <optional>

namespace derivean::application {

struct PlanetStepResult {
    simulation::time::SimulationClock target;
    std::optional<simulation::planet::PlanetState> candidate;
    render::world::PlanetSurfaceMapLayer solarIrradiance;
    double computeWallMilliseconds = 0.0;
};

} // namespace derivean::application
