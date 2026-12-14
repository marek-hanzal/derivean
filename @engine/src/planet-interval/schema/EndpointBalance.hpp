#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <vector>

namespace derivean::engine::planetInterval {
// End minus start, with angular momentum about the planet-coordinate origin. This covers the complete root
// material endpoints, excluding potential energy, external work, and any subinterval flux history.
struct EndpointBalance {
    std::vector<world::ComponentMass> components;
    double internalEnergyJoules = 0;
    double resolvedKineticEnergyJoules = 0;
    world::Vector3Double linearMomentumKilogramMetersPerSecond{};
    world::Vector3Double angularMomentumKilogramMetersSquaredPerSecond{};
    bool spatiallyVarying = false;
};
} // namespace derivean::engine::planetInterval
