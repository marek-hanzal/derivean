#pragma once
#include "mixture/schema/Constituent.hpp"
#include <limits>
#include <vector>

namespace derivean::simulation::thermodynamics::mixture {
struct Composition {
    std::vector<Constituent> constituents;
    double kilograms = 0;
    double minimumPressurePascals = 0;
    double maximumPressurePascals = std::numeric_limits<double>::max();
};
} // namespace derivean::simulation::thermodynamics::mixture
