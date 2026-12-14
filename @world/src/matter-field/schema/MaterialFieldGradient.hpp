#pragma once
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::world {
struct MaterialFieldGradient {
    MaterialFieldQuantity quantity;
    std::uint32_t component = 0; // Meaningful only for componentMass.
    // Density derivative along planet X, Y, Z in kg/m^4, J/m^4 or kg/(m^3 s).
    Vector3Double derivativePerMeter{};
};
} // namespace derivean::world
