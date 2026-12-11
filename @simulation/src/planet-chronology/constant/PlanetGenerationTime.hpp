#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::chronology {

// Scenario origin approximately 4.568 billion Julian years before the present.
// The generation horizon also sets the solar and tidal calibration interval.
inline constexpr double planetGenerationYears = 4'568'000'000.0;
inline constexpr time::SimulationClock planetGenerationEnd{planetGenerationYears * secondsPerJulianYear};
inline constexpr double maximumLiveAdvanceSeconds = secondsPerJulianYear;

} // namespace derivean::simulation::chronology
