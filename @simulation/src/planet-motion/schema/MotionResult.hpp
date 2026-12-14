#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-motion/schema/MotionReport.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <vector>

namespace derivean::simulation::motion {
struct MotionResult {
    world::MatterView matter;
    std::vector<thermodynamics::ThermodynamicState> material;
    gravity::GravityMechanics mechanics;
    MotionReport report;
};
} // namespace derivean::simulation::motion
