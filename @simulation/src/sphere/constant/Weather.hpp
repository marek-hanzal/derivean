#pragma once

#include "core/fn/Exact.hpp"

#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {

inline constexpr double WeatherScaleHeight = 8400.0; // m
inline constexpr double WeatherLapseRate = 0.0065;   // K/m

inline double weatherDatum(const SpherePlanet& planet) {
    return planet.surfaceWater > 0.0 && planet.seaLevel > DryWaterLevel ? planet.seaLevel : -4000.0;
}

// Effective column capacity (kg/m²) at the air column's surface temperature.
inline double vapourCapacity(double kelvin) {
    const double c = std::clamp(kelvin - 273.15, -50.0, 45.0);
    return 4.5 * exact::exp(17.67 * c / (c + 243.5));
}

} // namespace derivean::sim
