#pragma once
#include "mixture/fn/PressureTrial.hpp"

namespace derivean::simulation::thermodynamics::isentropic {
[[nodiscard]] std::optional<mixture::PressureTrial> localEntropy(const mixture::Composition& composition,
                                                                 double pressurePascals,
                                                                 double specificEntropyJoulesPerKilogramKelvin,
                                                                 double trialTemperatureKelvin, bool onSolidus);
} // namespace derivean::simulation::thermodynamics::isentropic
