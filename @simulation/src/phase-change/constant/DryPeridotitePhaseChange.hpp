#pragma once

#include "phase-change/schema/PhaseChangeProperties.hpp"

namespace derivean::simulation::phaseChange {

// Shallow, dry peridotite. Katz et al. (2003) Table 2 at zero pressure;
// fusion enthalpy from Monteux et al. (2016) Table 1. See docs/credits.md.
inline constexpr PhaseChangeProperties dryPeridotitePhaseChange{
    .solidusKelvin = 1'085.7 + 273.15,
    .liquidusKelvin = 1'780.0 + 273.15,
    .fusionEnthalpyJoulesPerKilogram = 400'000.0,
};

} // namespace derivean::simulation::phaseChange
