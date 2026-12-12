#pragma once

#include "chemistry/constant/MolarMass.hpp"

namespace derivean::simulation::atmosphere {

// Kilograms per mole of atoms or molecules, as used in the melt and column budgets.
inline constexpr double hydrogenMass = chemistry::kilogramsPerMole[chemistry::hydrogen];
inline constexpr double carbonMass = chemistry::kilogramsPerMole[chemistry::carbon];
inline constexpr double nitrogenMass = chemistry::kilogramsPerMole[chemistry::nitrogen];
inline constexpr double oxygenMass = chemistry::kilogramsPerMole[chemistry::oxygen];

inline constexpr double waterMass = 2.0 * hydrogenMass + oxygenMass;
inline constexpr double carbonDioxideMass = carbonMass + 2.0 * oxygenMass;

} // namespace derivean::simulation::atmosphere
