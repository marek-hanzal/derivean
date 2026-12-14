#pragma once
#include "planet-motion/schema/MotionResult.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

namespace derivean::simulation::motion {
struct MotionTrial {
    world::MatterView source;
    time::PhysicalInterval physical;
    MotionResult result;
};
} // namespace derivean::simulation::motion
