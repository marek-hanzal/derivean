#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include "matter/schema/ComponentMass.hpp"
#include <vector>

namespace derivean::engine::planetInterval {
// End minus start for homogeneous material in the production retained-matter or conservative-remap
// path. Angular momentum is about the planet-coordinate origin. This covers the complete root
// material endpoints, excluding potential energy, external work, and any subinterval flux history.
struct EndpointBalance {
    std::vector<world::ComponentMass> components;
    double internalEnergyJoules = 0;
    double resolvedKineticEnergyJoules = 0;
    world::Vector3Double linearMomentumKilogramMetersPerSecond{};
    world::Vector3Double angularMomentumKilogramMetersSquaredPerSecond{};
};
} // namespace derivean::engine::planetInterval
