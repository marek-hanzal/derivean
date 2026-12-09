#pragma once

#include "radial-cooling/schema/RadialCoolingState.hpp"
#include "planet/type/PlanetDiagnostics.hpp"

namespace derivean::application::ui {

[[nodiscard]] simulation::planet::PlanetDiagnostics buildCoolingDiagnostics(
    const simulation::radialCooling::RadialCoolingState& coolingState,
    double radiatingAreaSquareMeters
) noexcept;

} // namespace derivean::application::ui
