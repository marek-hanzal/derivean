#pragma once

#include "formation/schema/PrecursorBody.hpp"
#include "math/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::simulation::formation {

// In the barycentric frame at first contact. The two inventories are historical,
// never additional mass in the current planet.
struct PreImpactState {
    PrecursorBody target;
    PrecursorBody impactor;
    double angleRadians;
    double relativeSpeedMetersPerSecond;
    double kineticEnergyJoules;
    double mutualPotentialEnergyJoules;
    double orbitalAngularMomentumKilogramMetersSquaredPerSecond;
    double mechanicalEnergyJoules;
    math::Vector3Double contactNormal;
    std::uint32_t collisionCandidate{};
};

} // namespace derivean::simulation::formation
