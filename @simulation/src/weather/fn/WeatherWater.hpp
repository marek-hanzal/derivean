#pragma once

#include "weather/type/SpectralAir.hpp"
#include "weather/type/WeatherContext.hpp"

#include <optional>

namespace derivean::weather {

void projectWeatherSurface(SpectralAir& air, const WeatherSurfaceContext& ctx);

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

WeatherLakes projectWeatherLakes(const SpectralAir& air, const WeatherSurfaceContext& ctx);
void syncWeatherLakes(SpectralAir& air, WeatherLakes lakes,
                      std::optional<GeologicalWaterTargets> geology = std::nullopt);

} // namespace derivean::weather
