#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::planetView {
struct Camera {
    world::Vector3Double centerMeters;
    world::Vector3Double towardCamera;
    world::Vector3Double right;
    world::Vector3Double up;
    double widthMeters;
    double heightMeters;
    double depthMeters;
};
} // namespace derivean::engine::planetView
