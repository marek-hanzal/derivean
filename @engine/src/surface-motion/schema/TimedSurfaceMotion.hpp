#pragma once

#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::engine::surfaceExplorer {

// One player's complete held controls, with a one-shot jump edge.
struct TimedSurfaceMotion {
    simulation::time::SimulationClock clock{};
    SurfaceMotion motion{};
    double yawRadians = 0.0;
    double pitchRadians = 0.0;
    bool flying = false;
};

} // namespace derivean::engine::surfaceExplorer
