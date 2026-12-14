#pragma once
#include "mixture/fn/ComponentStates.hpp"

namespace derivean::simulation::thermodynamics::isentropic {
// Outside the section the nearest endpoint supplies only a signed residual.
// Check its volume before accepting any state as a solution.
[[nodiscard]] mixture::Result<ThermodynamicState> entropySection(const mixture::Composition& composition,
                                                                 double pressurePascals,
                                                                 double specificEntropyJoulesPerKilogramKelvin,
                                                                 double volumeCubicMeters);
} // namespace derivean::simulation::thermodynamics::isentropic
