#pragma once

#include "chronology/constant/JulianTime.hpp"

namespace derivean::simulation::astronomy {

// Planet generation horizon aligns to the December solstice (10.605 days before J2000.0).
inline constexpr double solsticeOffsetBeforeJ2000Seconds = 10.605 * chronology::secondsPerJulianDay;

} // namespace derivean::simulation::astronomy
