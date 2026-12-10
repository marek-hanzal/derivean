#pragma once

#include "solar-corona/schema/CoronalElectronDensityTerm.hpp"

#include <array>

namespace derivean::simulation::astronomy {

// Saito et al. (1970), as reproduced by Lemaire and Katsiyannis (2021),
// equation 1 without the added solar-wind term (see credits).
// Restrict rendering to the conservative inner range of the eclipse fit.
inline constexpr double saitoMinimumRadiusInSolarRadii = 1.05;
inline constexpr double saitoMaximumRadiusInSolarRadii = 3.0;
inline constexpr std::array<CoronalElectronDensityTerm, 3> saitoQuietSunDensityTerms{{
    {3.09e14, 16.0, 0.50, 1.0},
    {1.58e14, 6.0, 0.95, 1.0},
    {0.0251e14, 2.5, 1.0, 0.5},
}};

} // namespace derivean::simulation::astronomy
