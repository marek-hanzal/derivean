#pragma once

namespace derivean::simulation::planet {

// Intact basalt analogue, Schultz (1994), docs/credits.md.
inline constexpr double intactShearModulusPascals = 73.e9 / (2. * (1. + 0.25));
// Duration of a held comparison strain. Independent of the age and step of the world.
inline constexpr double supportDurationSeconds = 100000. * 31557600.;

} // namespace derivean::simulation::planet
