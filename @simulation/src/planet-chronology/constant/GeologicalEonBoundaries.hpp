#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::chronology {

// International Chronostratigraphic Chart v2024/12 (Cohen et al., 2013; ICS 2024),
// anchored to DeRivean's unified 4.568 billion Julian year planetary horizon:
// - Hadean / Archean (base Eoarchean): 4,031 +/- 3 Ma before present -> 537,000,000 yr after origin
// - Archean / Proterozoic: 2,500 Ma before present -> 2,068,000,000 yr after origin
// - Proterozoic / Phanerozoic: 538.8 Ma before present -> 4,029,200,000 yr after origin
inline constexpr double archeanStartYears = planetGenerationYears - 4'031'000'000.0;
inline constexpr double proterozoicStartYears = planetGenerationYears - 2'500'000'000.0;
inline constexpr double phanerozoicStartYears = planetGenerationYears - 538'800'000.0;

inline constexpr time::SimulationClock archeanStartClock{archeanStartYears * secondsPerJulianYear, 0.0};
inline constexpr time::SimulationClock proterozoicStartClock{proterozoicStartYears * secondsPerJulianYear, 0.0};
inline constexpr time::SimulationClock phanerozoicStartClock{phanerozoicStartYears * secondsPerJulianYear, 0.0};

} // namespace derivean::simulation::chronology
