#pragma once

#include "surface-motion/schema/TimedSurfaceMotion.hpp"

#include <deque>

namespace derivean::engine::surfaceExplorer {

struct SurfaceMotionTimeline {
    simulation::time::SimulationClock confirmed{};
    SurfaceMotion held{};
    std::deque<TimedSurfaceMotion> inputs;
};

} // namespace derivean::engine::surfaceExplorer
