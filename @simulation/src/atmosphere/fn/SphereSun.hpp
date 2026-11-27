#pragma once

#include "astronomy/type/Instant.hpp"
#include "astronomy/type/Sky.hpp"
#include "atmosphere/type/SphereSun.hpp"
#include "geometry/type/SphereGrid.hpp"

#include <vector>

namespace derivean::sim {

// Fills `sun` for every cell of `grid` from one sky (skyAt once per climate step, shared): the day's
// mean insolation, local solar time and noon height at the cell's centre as its up. The noon height
// is sin φ sin δ + cos φ cos δ = cos(φ − δ), floored at zero in polar night, with δ held at the
// instant's (the flat world's dailySwing reads the same from its declination); cos φ from the centre's
// equatorial components, so no libm call sets it.
void fillSphereSun(SphereSun& sun, const SphereGrid& grid, const Sky& sky);

// Per cell, the mean over one tropical year from `start` of the day's mean insolation, sampled on
// `samples` (at least 1) instants (k + ½) · year / samples after it: the sphere's meanInsolation (the
// flat world's describeRows), the reference the seasonal swing of the surface is measured from.
// Zonally symmetric to rounding, and the same north and south: the Sun stands 6.9 % brighter at the
// January perihelion than at the July aphelion, but the Earth passes it the faster in proportion
// (Kepler's second law), so the year's mean is the global K / (a² √(1 − e²)) times a profile even in
// sin φ that depends on the obliquity alone (Nadeau & McGehee 2021, §1).
// Across deep time it follows the luminosity of `start`'s age, held over the year. Throws
// std::invalid_argument for fewer than one sample.
std::vector<double> annualInsolation(const SphereGrid& grid, const Instant& start, int samples);

} // namespace derivean::sim
