#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "phase-change/constant/DryPeridotitePhaseChange.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] inline const phaseChange::PhaseChangeProperties& readPostImpactSilicatePhase(
    const mixtureRadialCooling::MixtureCoolingShell& shell) noexcept {
    const auto& phase = shell.constituentsPerSquareMeter.front().enthalpy.fusion;
    return phase.liquidusKelvin > phase.solidusKelvin ? phase : phaseChange::dryPeridotitePhaseChange;
}

} // namespace derivean::simulation::postImpact
