#pragma once

#include "equilibrium/schema/Model.hpp"
#include "equilibrium/schema/State.hpp"

#include <optional>

namespace derivean::simulation::equilibrium {

// Atom amounts are in moles. The return order matches Model::species.
// Unavailable thermodynamics, infeasibility and failed convergence yield no state.
[[nodiscard]] std::optional<State> solveAtPressureTemperature(const Model& model, const Amounts& amounts,
                                                              double pressurePascals, double temperatureKelvin);

[[nodiscard]] std::optional<State> solveAtVolumeEnergy(const Model& model, const Amounts& amounts,
                                                       double volumeCubicMeters, double internalEnergyJoules,
                                                       double pressureGuessPascals, double temperatureGuessKelvin);

} // namespace derivean::simulation::equilibrium
