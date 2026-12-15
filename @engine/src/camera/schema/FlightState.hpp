#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::camera {
// A transported horizontal axis preserves heading even when looking straight down at a pole.
struct FlightState {
    world::Vector3Double eyeMeters;
    world::Vector3Double right;
    world::Vector3Double outward;
    double pitchRadians = 0;
    double speedMetersPerSecond = 1;

    bool operator==(const FlightState&) const = default;
};
} // namespace derivean::engine::camera
