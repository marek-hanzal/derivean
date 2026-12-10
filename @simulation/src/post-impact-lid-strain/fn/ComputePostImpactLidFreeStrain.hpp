#pragma once

#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "silicate-elasticity/constant/ForsteriteThermalExpansion.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] constexpr double computePostImpactLidFreeStrain(
    double temperatureKelvin, double solidusKelvin = phaseChange::dryPeridotitePhaseChange.solidusKelvin) noexcept {
    // The solidus is the stress-free reference of the existing elastic lid.
    return silicateElasticity::forsteriteLinearThermalExpansionPerKelvinAt1200Kelvin *
           (temperatureKelvin - solidusKelvin);
}

} // namespace derivean::simulation::postImpact
