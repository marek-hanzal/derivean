#pragma once

#include "thermodynamics/schema/MaterialEquationOfState.hpp"

#include <span>

namespace derivean::simulation::radialMechanics {

// Exact piecewise-linear temperature inversion of sum_s m_s u_s(P, T) = internalEnergyJoules
// matching thermodynamics/fn/EnergyTemperature.cpp without dynamic allocation for small species counts.
[[nodiscard]] double solveCellTemperatureFromSpeciesEnergy(
    std::span<const double> speciesMassesKilograms,
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations, double pressurePascals,
    double internalEnergyJoules);

} // namespace derivean::simulation::radialMechanics
