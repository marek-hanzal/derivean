#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/type/SimulationClock.hpp"

namespace derivean::simulation::chronology {

// International Chronostratigraphic Chart v2024/12 (Cohen et al., 2013; ICS 2024),
// anchored to DeRivean's 4.500 billion Julian year planetary generation horizon:
// - Hadean / Archean (base Eoarchean): 4,031 +/- 3 Ma before present -> 469,000,000 yr after impact
// - Archean / Proterozoic: 2,500 Ma before present -> 2,000,000,000 yr after impact
// - Proterozoic / Phanerozoic: 538.8 Ma before present -> 3,961,200,000 yr after impact
inline constexpr double archeanStartYears = planetGenerationYears - 4'031'000'000.0;
inline constexpr double proterozoicStartYears = planetGenerationYears - 2'500'000'000.0;
inline constexpr double phanerozoicStartYears = planetGenerationYears - 538'800'000.0;

inline constexpr time::SimulationClock archeanStartClock{archeanStartYears * secondsPerJulianYear, 0.0};
inline constexpr time::SimulationClock proterozoicStartClock{proterozoicStartYears * secondsPerJulianYear, 0.0};
inline constexpr time::SimulationClock phanerozoicStartClock{phanerozoicStartYears * secondsPerJulianYear, 0.0};

} // namespace derivean::simulation::chronology
