#pragma once
#include "thermodynamics/schema/ComponentLaw.hpp"

namespace derivean::simulation::thermodynamics::mixture {
struct Constituent {
    const ComponentLaw* law;
    double kilograms;
};
} // namespace derivean::simulation::thermodynamics::mixture
