#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>
#include <vector>

namespace derivean::engine::planetDiagnostics {
// S01 inventory across every material owner on one boundary, in component-key order.
struct PlanetMaterialTotals {
    std::size_t materialOwnerCount;
    std::vector<world::ComponentMass> componentMasses;
    double massKilograms;
    double internalEnergyJoules;
    world::Vector3Double momentumKilogramMetersPerSecond;
};
} // namespace derivean::engine::planetDiagnostics
