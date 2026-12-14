#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <numbers>

namespace derivean::engine::voxelView {
struct View {
    world::Vector3Double surfaceMeters;
    world::Vector3Double outwardDirection{0, 0, 1};
    world::Vector3Double focusOffsetMeters;
    double azimuthRadians = 0;
    double elevationRadians = std::numbers::pi_v<double> / 3;
    double spanMeters = 2;
};
} // namespace derivean::engine::voxelView
