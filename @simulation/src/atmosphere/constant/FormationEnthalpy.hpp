#pragma once

#include "atmosphere/schema/AtmosphereColumn.hpp"

namespace derivean::simulation::atmosphere {

// CODATA in NIST Chemistry WebBook (see docs/credits.md), in Gas order.
// Only the elements H2, N2 and O2 in their standard states have zero reference here.
inline constexpr std::array formationEnthalpyJoulesPerMole{0., -241826., -110530., -393510., 0., 0.};
static_assert(formationEnthalpyJoulesPerMole.size() == gasCount);

} // namespace derivean::simulation::atmosphere
