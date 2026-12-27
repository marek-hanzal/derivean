#pragma once

#include "matter/schema/ComponentMass.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <vector>

namespace derivean::engine::planetDiagnostics {

// Signed endpoint differences across a committed interval, in component-key order.
struct PlanetMaterialChange {
    std::vector<world::ComponentMass> componentMasses;
    double internalEnergyJoules = 0.0;
    core::Vector3Double externalLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double externalAngularMomentumKilogramMetersSquaredPerSecond{};
};

} // namespace derivean::engine::planetDiagnostics
