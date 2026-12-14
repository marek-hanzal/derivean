#pragma once
#include "mixture/fn/PressureTrial.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] thermodynamics::mixture::Result<thermodynamics::ThermodynamicState> recoverEquilibrium(
    std::span<const world::ComponentMass> components, std::span<const thermodynamics::ComponentLaw> laws,
    const thermodynamics::mixture::Composition& composition, thermodynamics::mixture::Inventory inventory);
[[nodiscard]] thermodynamics::mixture::Result<double> acousticSpeed(
    std::span<const world::ComponentMass> components, std::span<const thermodynamics::ComponentLaw> laws,
    const thermodynamics::mixture::Composition& composition, const thermodynamics::ThermodynamicState& state);
} // namespace derivean::simulation::motion
