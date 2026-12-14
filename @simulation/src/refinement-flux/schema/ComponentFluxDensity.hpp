#pragma once
#include <cstdint>

namespace derivean::simulation::transfer {
struct ComponentFluxDensity {
    std::uint32_t component;
    double kilogramsPerSquareMeterSecond;
};
} // namespace derivean::simulation::transfer
