#pragma once

#include "matter/schema/ComponentMass.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstddef>
#include <vector>

namespace derivean::engine::planetDiagnostics {

// Conserved planetary inventory across all Voronoi columns and the central core, in component-key order.
struct PlanetMaterialTotals {
    std::size_t materialOwnerCount = 0U;
    std::vector<world::ComponentMass> componentMasses;
    double massKilograms = 0.0;
    double internalEnergyJoules = 0.0;
    core::Vector3Double externalLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double externalAngularMomentumKilogramMetersSquaredPerSecond{};
};

} // namespace derivean::engine::planetDiagnostics
