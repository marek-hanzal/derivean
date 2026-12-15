#pragma once
#include "terrain-selection/schema/VisibilityPlane.hpp"
#include <array>

namespace derivean::engine::terrainDetail {
struct Visibility {
    world::Vector3Double eyeMeters;
    std::array<VisibilityPlane, 6> planes;
    double focalLengthPixels;
    VisibilityPlane detailLimit;
    double tileHalfDepthMeters;
};
} // namespace derivean::engine::terrainDetail
