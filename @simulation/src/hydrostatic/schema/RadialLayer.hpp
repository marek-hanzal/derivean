#pragma once
#include "hydrostatic/schema/ComponentFraction.hpp"
#include "thermodynamics/schema/LiquidMassFraction.hpp"
#include <cstddef>
#include <optional>
#include <vector>

namespace derivean::simulation::hydrostatic {
enum class ShellSpacing { uniformMass, uniformCubeRootMass, refinedBoundaries };

struct RadialLayer {
    // The preceding layer ends where this one begins. The first starts at zero.
    double outerMassFraction;
    std::size_t shellCount;
    std::vector<ComponentFraction> components;
    double temperatureKelvin;
    std::vector<thermodynamics::LiquidMassFraction> liquidMassFractions{};
    std::optional<double> specificInternalEnergyJoulesPerKilogram{};
    ShellSpacing spacing = ShellSpacing::uniformMass;
};
} // namespace derivean::simulation::hydrostatic
