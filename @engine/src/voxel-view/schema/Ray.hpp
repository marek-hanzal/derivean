#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::voxelView {
struct Ray {
    world::Vector3Double originMeters;
    world::Vector3Double originRelativeMeters;
    world::Vector3Double direction;
    double maximumDistanceMeters;
};
} // namespace derivean::engine::voxelView
