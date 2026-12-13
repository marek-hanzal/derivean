#pragma once

#include "atmosphere/schema/AtmosphereColumn.hpp"

namespace derivean::simulation::atmosphere {

// McBride et al. (2002), appendix D, second record of each gas at 298.15 K.
// H2, N2 and O2 are the elements in their standard states.
inline constexpr std::array glennFormationEnthalpyJoulesPerMole{
    0., -241826., -110535.196, -393510., 0., 0., 217998.828, 249175.003, 37278.206, 472680., 91271.310};
static_assert(glennFormationEnthalpyJoulesPerMole.size() == gasCount);

// Preserve the CODATA basis for H2O, CO and CO2 (see docs/credits.md).
// Of these, only the CO value differs from the Glenn table.
inline constexpr auto formationEnthalpyJoulesPerMole = [] {
    auto values = glennFormationEnthalpyJoulesPerMole;
    values[carbonMonoxide] = -110530.;
    return values;
}();

} // namespace derivean::simulation::atmosphere
