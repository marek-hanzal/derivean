#pragma once
#include "mixture/fn/ComponentStates.hpp"

namespace derivean::simulation::thermodynamics::isentropic {
[[nodiscard]] mixture::Result<ThermodynamicState> entropySection(const mixture::Composition& composition,
                                                                 double pressurePascals,
                                                                 double specificEntropyJoulesPerKilogramKelvin,
                                                                 double volumeCubicMeters);
} // namespace derivean::simulation::thermodynamics::isentropic
