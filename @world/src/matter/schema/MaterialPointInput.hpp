#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <vector>

namespace derivean::world {
struct MaterialPointInput {
    MaterialVolume extent;
    std::vector<ComponentMass> components;
    double internalEnergyJoules;
    Vector3Double momentumKilogramMetersPerSecond;
    std::vector<MaterialFieldGradient> fieldGradients{};
};
} // namespace derivean::world
