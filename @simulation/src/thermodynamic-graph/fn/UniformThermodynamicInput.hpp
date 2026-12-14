#pragma once
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include <algorithm>
#include <span>

namespace derivean::simulation::thermal {
// The occupied equilibrium inversion depends on component densities and internal energy density.
[[nodiscard]] inline bool hasThermodynamicFieldGradients(std::span<const world::MaterialFieldGradient> gradients) {
    return std::ranges::any_of(gradients, [](const auto& gradient) {
        switch (gradient.quantity) {
        case world::MaterialFieldQuantity::componentMass:
        case world::MaterialFieldQuantity::internalEnergy:
            return true;
        case world::MaterialFieldQuantity::momentumX:
        case world::MaterialFieldQuantity::momentumY:
        case world::MaterialFieldQuantity::momentumZ:
            return false;
        }
        // An unknown quantity cannot establish uniform thermodynamic input.
        return true;
    });
}
} // namespace derivean::simulation::thermal
