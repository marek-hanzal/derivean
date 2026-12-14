#pragma once
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include <algorithm>
#include <span>

namespace derivean::simulation::thermal {
// The occupied equilibrium inversion depends on component densities and internal energy density.
[[nodiscard]] inline bool hasThermodynamicFieldGradients(std::span<const world::MaterialFieldGradient> gradients) {
    return std::ranges::any_of(gradients, [](const auto& gradient) {
        return gradient.quantity == world::MaterialFieldQuantity::componentMass ||
               gradient.quantity == world::MaterialFieldQuantity::internalEnergy;
    });
}
} // namespace derivean::simulation::thermal
