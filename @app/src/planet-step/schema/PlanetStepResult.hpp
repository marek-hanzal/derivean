#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet/schema/PlanetState.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <memory>
#include <optional>

namespace derivean::application {

struct PlanetStepResult {
    simulation::time::SimulationClock inputClock;
    simulation::time::SimulationClock target;
    std::optional<simulation::planet::PlanetState> candidate;
    std::shared_ptr<const simulation::planet::PlanetMaterials> inputMaterials;
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> inputTerrain;
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> terrain;
    render::world::PlanetSurfaceMap surfaceMap;
    double computeWallMilliseconds = 0.0;
};

} // namespace derivean::application
