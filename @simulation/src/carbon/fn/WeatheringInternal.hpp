#pragma once

#include "geometry/constant/Sphere.hpp"

#include <numbers>

namespace derivean::carbon {

inline constexpr double WeatheringPlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
inline constexpr double WeatheringReferenceLandArea = 0.29 * WeatheringPlanetArea;
inline constexpr double WeatheringReferenceOceanArea = WeatheringPlanetArea - WeatheringReferenceLandArea;
inline constexpr double ContinentalTemperatureScale = 25.0;

} // namespace derivean::carbon
