#pragma once

#include "formation/schema/PrecursorBody.hpp"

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
};

} // namespace derivean::simulation::formation
