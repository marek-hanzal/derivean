#pragma once
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include <cstdint>

namespace derivean::simulation::thermodynamics {
struct ComponentLaw {
    std::uint32_t component{};
    MaterialEquationOfState equationOfState{};
};
} // namespace derivean::simulation::thermodynamics
