#pragma once

#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::world {

// Advances the player across the spherical planet and queues GPU-side domain shifts when re-anchoring.
void moveSurfaceCameraAndReanchor(
    SimulationWorldState& worldState,
    float deltaEastMeters,
    float deltaNorthMeters,
    float deltaUpMeters
);

} // namespace derivean::engine::world
