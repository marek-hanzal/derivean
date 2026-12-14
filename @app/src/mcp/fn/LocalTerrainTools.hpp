#pragma once
#include "planet/service/PlanetControl.hpp"
#include <nlohmann/json.hpp>

namespace derivean::application {
[[nodiscard]] bool hasFlightImage(const LocalTerrainFrame& local);
[[nodiscard]] PlanetControl::Result editLocalTerrain(PlanetControl& planet, bool headless,
                                                     const nlohmann::json& arguments);
[[nodiscard]] nlohmann::json queryLocalTerrain(const PlanetControl& planet, bool headless,
                                               const nlohmann::json& arguments);
} // namespace derivean::application
