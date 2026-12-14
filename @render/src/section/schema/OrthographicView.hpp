#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::render {
struct OrthographicView {
    world::Vector3Double centerMeters;
    world::Vector3Double towardCamera;
    world::Vector3Double up;
    double heightMeters;
    double depthMeters;
};
} // namespace derivean::render
