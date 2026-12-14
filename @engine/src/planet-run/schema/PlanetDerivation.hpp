#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <memory>
#include <stop_token>
#include <vector>

namespace derivean::engine::planetRun {
struct PlanetDerivation {
    world::MatterView source;
    std::shared_ptr<const std::vector<std::size_t>> layerByPoint;
    simulation::gravity::GravityMechanics mechanics;
    std::stop_token cancellation;
    simulation::motion::MotionLimits motionLimits{};
};
} // namespace derivean::engine::planetRun
