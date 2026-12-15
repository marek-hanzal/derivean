#pragma once
#include "thermodynamics/schema/BoundComponent.hpp"
#include <array>
#include <cstddef>
#include <vector>

namespace derivean::simulation::thermodynamics {
inline constexpr std::size_t inlineCompositionCapacity = 16;

struct BoundComposition {
    std::array<BoundComponent, inlineCompositionCapacity> inlineComponents{};
    std::size_t inlineCount = 0;
    std::vector<BoundComponent> overflowComponents{};
    double totalMassKilograms = 0.0;
    double minimumPressurePascals = 0.0;
    double maximumPressurePascals = 0.0;
    double maximumTemperatureKelvin = 0.0;
};
} // namespace derivean::simulation::thermodynamics
