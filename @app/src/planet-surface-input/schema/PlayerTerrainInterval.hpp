#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"
#include "time/schema/SimulationClock.hpp"

#include <memory>

namespace derivean::application {

// A retired terrain remains authoritative through its last granted player instant.
// The open interval ends at playerTargetClock on the current planetary terrain.
struct PlayerTerrainInterval {
    simulation::time::SimulationClock end;
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> terrain;
};

} // namespace derivean::application
