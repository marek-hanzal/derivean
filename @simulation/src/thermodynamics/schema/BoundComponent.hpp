#pragma once
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

namespace derivean::simulation::thermodynamics {
struct BoundComponent {
    const MaterialEquationOfState* equation = nullptr;
    double massKilograms = 0.0;
    double minimumPressurePascals = 0.0;
    double maximumPressurePascals = 0.0;
};
} // namespace derivean::simulation::thermodynamics
