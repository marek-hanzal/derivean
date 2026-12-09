#pragma once

#include "radiative-cooling/schema/RadiativeCoolingState.hpp"
#include "radiative-cooling/schema/ThermalReservoir.hpp"

namespace derivean::simulation::radiativeCooling {

// Fixed positive heat capacity, emissivity in [0, 1], nonnegative initial energy and elapsed time.
// The reservoir receives no incident radiation and does no mechanical work.
[[nodiscard]] RadiativeCoolingState evaluateRadiativeCooling(
    const ThermalReservoir& reservoir,
    double elapsedSeconds
) noexcept;

} // namespace derivean::simulation::radiativeCooling
