#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "orbit/time/schema/DesktopTimeJumpPreset.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <array>

namespace derivean::application::orbit {

inline constexpr double secondsPerDay = simulation::chronology::secondsPerJulianDay;
using simulation::chronology::secondsPerJulianYear;

inline constexpr std::array<DesktopTimeJumpPreset, 15> desktopTimeJumpPresets = {{
    {"jump-one-hour", SDLK_UNKNOWN, 60.0 * 60.0},
    {"jump-one-day", SDLK_1, secondsPerDay},
    {"jump-ten-days", SDLK_2, 10.0 * secondsPerDay},
    {"jump-hundred-days", SDLK_3, 100.0 * secondsPerDay},
    {"jump-one-year", SDLK_4, secondsPerJulianYear},
    {"jump-ten-years", SDLK_5, 10.0 * secondsPerJulianYear},
    {"jump-hundred-years", SDLK_6, 100.0 * secondsPerJulianYear},
    {"jump-thousand-years", SDLK_7, 1000.0 * secondsPerJulianYear},
    {"jump-ten-thousand-years", SDLK_UNKNOWN, 10'000.0 * secondsPerJulianYear},
    {"jump-hundred-thousand-years", SDLK_8, 100'000.0 * secondsPerJulianYear},
    {"jump-million-years", SDLK_9, 1'000'000.0 * secondsPerJulianYear},
    {"jump-ten-million-years", SDLK_UNKNOWN, 10'000'000.0 * secondsPerJulianYear},
    {"jump-hundred-million-years", SDLK_UNKNOWN, 100'000'000.0 * secondsPerJulianYear},
    {"jump-five-hundred-million-years", SDLK_UNKNOWN, 500'000'000.0 * secondsPerJulianYear},
    {"finish-planet-generation", SDLK_UNKNOWN, simulation::chronology::planetGenerationEnd.epochSeconds},
}};

} // namespace derivean::application::orbit
