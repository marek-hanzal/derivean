#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "vector/schema/Vector3Double.hpp"
#include <vector>

namespace derivean::engine::planetInterval {
// End minus start, with angular momentum about the planet-coordinate origin. This covers the complete root
// material endpoints, excluding potential energy, external work, and any subinterval flux history.
struct EndpointBalance {
    std::vector<world::ComponentMass> components;
    double internalEnergyJoules = 0;
    double resolvedKineticEnergyJoules = 0;
    core::Vector3Double linearMomentumKilogramMetersPerSecond{};
    core::Vector3Double angularMomentumKilogramMetersSquaredPerSecond{};
    core::Vector3Double externalLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double externalAngularMomentumKilogramMetersSquaredPerSecond{};
    bool spatiallyVarying = false;
};
} // namespace derivean::engine::planetInterval
