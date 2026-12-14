#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainDetail {
struct VisibilityPlane {
    world::Vector3Double inward;
    double offsetMeters;
};
} // namespace derivean::engine::terrainDetail
