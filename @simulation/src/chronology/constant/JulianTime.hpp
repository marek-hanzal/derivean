#pragma once

namespace derivean::simulation::chronology {

// IAU exact Julian time units. See the chronology references in docs/credits.md.
inline constexpr double secondsPerJulianDay = 86400.0;
inline constexpr double secondsPerJulianYear = 365.25 * secondsPerJulianDay;

} // namespace derivean::simulation::chronology
