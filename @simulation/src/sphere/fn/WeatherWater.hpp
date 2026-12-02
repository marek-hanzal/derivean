#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <optional>

namespace derivean::sim {

void projectWeatherSurface(SpectralAir& air, const SpherePlanet& planet);

struct WeatherLakes {
    std::vector<double> cover;
    std::vector<double> targetMassKg;
};

struct GeologicalWaterTargets {
    double interiorMassKg;
    double condensedMassKg;
    double riverMassKg{};
    double escapedMassKg{};
};

WeatherLakes projectWeatherLakes(const SpectralAir& air, const SpherePlanet& planet);
void syncWeatherLakes(SpectralAir& air, WeatherLakes lakes,
                      std::optional<GeologicalWaterTargets> geology = std::nullopt);

} // namespace derivean::sim
