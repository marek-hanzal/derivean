#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::engine::voxelView {
struct Projection {
    world::Vector3Double originMeters;
    world::Vector3Double centerRelativeMeters;
    world::Vector3Double towardCamera;
    world::Vector3Double right;
    world::Vector3Double up;
    double widthMeters;
    double heightMeters;
    double depthMeters;
    double metersPerPixel;
    std::uint32_t widthPixels;
    std::uint32_t heightPixels;
};
} // namespace derivean::engine::voxelView
