#pragma once

#include "matter/schema/ComponentMass.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <vector>

namespace derivean::engine::planetInterval {

// End minus start across the whole-planet column and core balance endpoints.
struct EndpointBalance {
    std::vector<world::ComponentMass> components;
    double internalEnergyJoules = 0.0;
    core::Vector3Double externalLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double externalAngularMomentumKilogramMetersSquaredPerSecond{};
};

} // namespace derivean::engine::planetInterval
