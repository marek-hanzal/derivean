#pragma once

#include <array>
#include <cstddef>

namespace derivean::simulation::equilibrium {

// Symmetric Margules terms between the last member and each of the first
// two in the model's phase order. Each coefficient is U + P V - T S.
struct TernaryInteraction {
    std::size_t phase{};
    std::array<double, 2> internalEnergyJoulesPerMole{};
    std::array<double, 2> volumeCubicMetersPerMole{};
    std::array<double, 2> entropyJoulesPerMoleKelvin{};
};

} // namespace derivean::simulation::equilibrium
