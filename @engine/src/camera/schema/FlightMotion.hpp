#pragma once

namespace derivean::engine::camera {
// Apply the turn and speed change before moving. Axes are signed fractions in [-1, 1].
struct FlightMotion {
    double turnRightRadians = 0;
    double lookUpRadians = 0;
    double speedDoublings = 0;
    double forward = 0;
    double right = 0;
    double outward = 0;
    double elapsedSeconds = 0;

    bool operator==(const FlightMotion&) const = default;
};
} // namespace derivean::engine::camera
