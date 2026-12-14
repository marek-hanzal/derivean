#pragma once
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include <algorithm>
#include <span>

namespace derivean::world {
[[nodiscard]] inline bool hasOnlyNonMassGradients(std::span<const MaterialFieldGradient> gradients) {
    return std::ranges::all_of(gradients, [](const auto& gradient) {
        switch (gradient.quantity) {
        case MaterialFieldQuantity::componentMass:
            return false;
        case MaterialFieldQuantity::internalEnergy:
        case MaterialFieldQuantity::momentumX:
        case MaterialFieldQuantity::momentumY:
        case MaterialFieldQuantity::momentumZ:
            return true;
        }
        // An unknown quantity cannot establish uniform mass density.
        return false;
    });
}
} // namespace derivean::world
