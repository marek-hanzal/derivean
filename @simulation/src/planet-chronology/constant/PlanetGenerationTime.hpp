#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "time/type/SimulationClock.hpp"

namespace derivean::simulation::chronology {

// DeRivean's nominal post-impact scenario. This exact gameplay boundary is not a measured impact date.
inline constexpr double planetGenerationYears = 4'500'000'000.0;
inline constexpr time::SimulationClock planetGenerationEnd{planetGenerationYears * secondsPerJulianYear};
inline constexpr double maximumLiveAdvanceSeconds = secondsPerJulianYear;

} // namespace derivean::simulation::chronology
