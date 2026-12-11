#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::chronology {

// Authoritative 4.568 billion Julian year planetary horizon (Solar System CAI age, Connelly et al. 2012),
// unified across radiogenic decay, Faint Young Sun luminosity, tidal spin-down, and ICS 2024 eon boundaries.
inline constexpr double planetGenerationYears = 4'568'000'000.0;
inline constexpr time::SimulationClock planetGenerationEnd{planetGenerationYears * secondsPerJulianYear};
inline constexpr double maximumLiveAdvanceSeconds = secondsPerJulianYear;

} // namespace derivean::simulation::chronology
