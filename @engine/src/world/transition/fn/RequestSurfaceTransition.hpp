#pragma once

#include "world/type/SimulationWorldState.hpp"
#include "math/type/Vector3Double.hpp"

namespace derivean::engine::world {

void landAtPlanetDirection(
    SimulationWorldState& worldState,
    const simulation::math::Vector3Double& unitDirection
);

void switchActiveViewMode(SimulationWorldState& worldState, camera::ViewMode targetViewMode);

} // namespace derivean::engine::world
