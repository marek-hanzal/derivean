#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "planet-diagnostics/schema/ResolvedMotion.hpp"
#include <vector>

namespace derivean::engine::planetDiagnostics {
// Signed endpoint differences, in component-key order. No work, flux or subinterval balance is implied.
struct PlanetMaterialChange {
    std::vector<world::ComponentMass> componentMasses;
    double internalEnergyJoules;
    core::Vector3Double momentumKilogramMetersPerSecond;
    ResolvedMotion resolvedMotion;
    core::Vector3Double externalLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double externalAngularMomentumKilogramMetersSquaredPerSecond{};
};
} // namespace derivean::engine::planetDiagnostics
