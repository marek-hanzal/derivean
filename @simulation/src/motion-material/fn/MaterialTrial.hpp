#pragma once
#include "mixture/fn/PressureTrial.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::optional<thermodynamics::mixture::PressureTrial> materialTrial(
    const thermodynamics::mixture::Composition& composition, double pressurePascals, double temperatureKelvin);
[[nodiscard]] std::optional<thermodynamics::mixture::PressureTrial> meltingTrial(
    const thermodynamics::mixture::Composition& composition, double pressurePascals);
} // namespace derivean::simulation::motion
