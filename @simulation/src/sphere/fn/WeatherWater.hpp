#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

inline constexpr double WeatherWaterDensity = 1000.0; // kg/m³ liquid water equivalent

void projectWeatherSurface(SpectralAir& air, const SpherePlanet& planet);

struct WeatherLakes {
    std::vector<double> cover;
    std::vector<double> targetMassKg;
};

WeatherLakes projectWeatherLakes(const SpectralAir& air, const SpherePlanet& planet);
void syncWeatherLakes(SpectralAir& air, WeatherLakes lakes);

} // namespace derivean::sim
