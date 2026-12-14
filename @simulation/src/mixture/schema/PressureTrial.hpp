#pragma once
#include "mixture/schema/Balance.hpp"
#include "thermodynamics/schema/ComponentEquilibrium.hpp"
#include <cstdint>
#include <vector>

namespace derivean::simulation::thermodynamics::mixture {
struct PressureTrial {
    double temperatureKelvin;
    std::vector<ComponentEquilibrium> equilibria;
    Balance balance;
    double adjacentEnthalpyResolutionJoules = 0;
    bool outsideTemperatureRange = false;
    bool outsideIntersectionEnergyRange = false;
    std::vector<std::uint32_t> ambiguousComponents{};
};
} // namespace derivean::simulation::thermodynamics::mixture
