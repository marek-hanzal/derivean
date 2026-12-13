#pragma once

#include "chronology/constant/JulianTime.hpp"

namespace derivean::simulation::planet {

// Intact basalt analogue, Schultz (1994), docs/credits.md.
inline constexpr double intactShearModulusPascals = 73.e9 / (2. * (1. + 0.25));
// Schultz (1994), Table 1, docs/credits.md. Use rock-mass range midpoints for
// macroscopic failure, even though elastic strain acts on intact crystals.
inline constexpr double maximumTensileStrengthPascals = (0.2e6 + 2.e6) / 2.;
// Duration of a held comparison strain. Independent of the age and step of the world.
inline constexpr double supportDurationSeconds = 100000. * chronology::secondsPerJulianYear;

} // namespace derivean::simulation::planet
