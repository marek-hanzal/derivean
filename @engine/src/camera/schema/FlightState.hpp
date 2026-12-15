#pragma once
#include "camera/schema/FlightHorizon.hpp"
#include <optional>

namespace derivean::engine::camera {
// The transported right axis stays tangent to the radius even when the displayed horizon is local.
struct FlightState {
    world::Vector3Double eyeMeters;
    world::Vector3Double right;
    world::Vector3Double outward;
    double pitchRadians = 0;
    double speedMetersPerSecond = 1;
    std::optional<FlightHorizon> horizon{};
    // At a ridge the current horizon is radial, but a player still wants the next face evaluated.
    bool preferLocalHorizon = false;

    bool operator==(const FlightState&) const = default;
};
} // namespace derivean::engine::camera
