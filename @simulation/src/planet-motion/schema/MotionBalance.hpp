#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion {
struct MotionBalance {
    double internalEnergyChangeJoules = 0;
    double kineticEnergyChangeJoules = 0;
    double potentialEnergyChangeJoules = 0;
    double energyResidualJoules = 0;
    double energyExchangeJoules = 0;
    double energyAllowanceJoules = 0;
    world::Vector3Double momentumResidualKilogramMetersPerSecond{};
    world::Vector3Double angularMomentumResidualKilogramSquareMetersPerSecond{};
    world::Vector3Double centerOfMassResidualMeters{};
};
} // namespace derivean::simulation::motion
