#pragma once
#include "mixture/fn/PressureTrial.hpp"

namespace derivean::simulation::thermodynamics::isentropic {
[[nodiscard]] std::optional<mixture::PressureTrial> materialTrial(const mixture::Composition& composition,
                                                                  double pressurePascals, double temperatureKelvin);
[[nodiscard]] std::optional<mixture::PressureTrial> meltingTrial(const mixture::Composition& composition,
                                                                 double pressurePascals);
} // namespace derivean::simulation::thermodynamics::isentropic
