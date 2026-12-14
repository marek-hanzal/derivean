#pragma once
#include <cstdint>

namespace derivean::simulation::thermodynamics {
struct LiquidMassFraction {
    std::uint32_t component;
    double fraction;
};
} // namespace derivean::simulation::thermodynamics
