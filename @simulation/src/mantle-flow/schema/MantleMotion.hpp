#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <array>

namespace derivean::simulation::planet {

struct MantleMotion {
    world::Vector3Double velocityMetersPerSecond{};
    // Signed out of this volume in FacePart side order. The opposite side
    // of an internal contact has the same magnitude with the opposite sign.
    std::array<double, 6> outwardVolumeRateCubicMetersPerSecond{};

    bool operator==(const MantleMotion& other) const noexcept {
        const auto& velocity = other.velocityMetersPerSecond;
        return velocityMetersPerSecond.coordinateX == velocity.coordinateX &&
               velocityMetersPerSecond.coordinateY == velocity.coordinateY &&
               velocityMetersPerSecond.coordinateZ == velocity.coordinateZ &&
               outwardVolumeRateCubicMetersPerSecond == other.outwardVolumeRateCubicMetersPerSecond;
    }
};

} // namespace derivean::simulation::planet
