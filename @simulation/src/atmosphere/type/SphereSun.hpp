#pragma once

#include <vector>

namespace derivean::sim {

// The Sun over the sphere's cells at one instant (S4.4; S4 plan, point 4), from S2's sky
// (docs/handoff/astronomy.md, §6 Contracts): what the flat world reads per row from its calendar
// (dailyInsolation × the solar constant, declinationOn, hourOfDay, the noon height in dailySwing),
// per cell and in W/m², with the Earth's distance (1/r²) and the deep-time luminosity in it.
struct SphereSun {
    double declination{};          // rad, of the Sun against the equator of date (sunDeclination)
    double irradiance{};           // W/m² across the Sun's direction at the Earth's distance
    std::vector<double> daily;     // W/m² per cell above the air: the day's mean (dailyMeanInsolation)
    std::vector<double> hour;      // h per cell in [0, 24): apparent local solar time (solarTime)
    std::vector<double> noon;      // per cell, the sine of the Sun's height at local noon, at least 0
};

} // namespace derivean::sim
