#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet/schema/PlanetState.hpp"

#include <optional>

namespace derivean::application {

struct PlanetStepResult {
    simulation::time::SimulationClock target;
    std::optional<simulation::planet::PlanetState> candidate;
    std::shared_ptr<const simulation::planet::PlanetMaterials> inputMaterials;
    render::world::PlanetSurfaceMap map;
    double computeWallMilliseconds = 0.0;
};

} // namespace derivean::application
