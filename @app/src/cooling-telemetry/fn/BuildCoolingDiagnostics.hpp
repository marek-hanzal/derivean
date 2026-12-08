#pragma once

#include "radiative-cooling/schema/RadiativeCoolingState.hpp"
#include "planet/type/PlanetDiagnostics.hpp"

namespace derivean::application::ui {

[[nodiscard]] simulation::planet::PlanetDiagnostics buildCoolingDiagnostics(
    const simulation::radiativeCooling::RadiativeCoolingState& coolingState,
    double initialEnergyJoulesPerSquareMeter,
    double radiatingAreaSquareMeters
) noexcept;

} // namespace derivean::application::ui
