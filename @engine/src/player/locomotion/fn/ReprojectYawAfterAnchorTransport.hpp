#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"

#include <cmath>

namespace derivean::engine::player {

inline float reprojectYawAfterAnchorTransport(
    float yawRadians,
    const simulation::math::Vector3Double& previousEast,
    const simulation::math::Vector3Double& previousNorth,
    const simulation::math::Vector3Double& nextEast,
    const simulation::math::Vector3Double& nextNorth
) noexcept {
    const double sinYaw = std::sin(static_cast<double>(yawRadians));
    const double cosYaw = std::cos(static_cast<double>(yawRadians));
    const auto worldForward = simulation::math::addVectors(
        simulation::math::scaleVector(previousEast, sinYaw),
        simulation::math::scaleVector(previousNorth, cosYaw)
    );
    const double nextEastComponent = simulation::math::computeDotProduct(worldForward, nextEast);
    const double nextNorthComponent = simulation::math::computeDotProduct(worldForward, nextNorth);
    if (std::hypot(nextEastComponent, nextNorthComponent) < 1.0e-5) {
        return yawRadians;
    }
    return static_cast<float>(std::atan2(nextEastComponent, nextNorthComponent));
}

} // namespace derivean::engine::player
