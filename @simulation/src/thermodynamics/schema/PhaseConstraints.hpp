#pragma once
#include "thermodynamics/schema/LiquidMassFraction.hpp"
#include <optional>
#include <span>

namespace derivean::simulation::thermodynamics {
struct PhaseConstraints {
    std::span<const LiquidMassFraction> liquidMassFractions{};
    std::optional<double> internalEnergyJoules{};
};
} // namespace derivean::simulation::thermodynamics
