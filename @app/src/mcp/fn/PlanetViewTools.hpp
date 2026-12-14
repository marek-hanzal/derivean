#pragma once
#include "planet/service/PlanetControl.hpp"
#include <nlohmann/json.hpp>

namespace derivean::application {
[[nodiscard]] PlanetControl::Result editPlanetView(PlanetControl& planet, const nlohmann::json& arguments);
[[nodiscard]] std::expected<nlohmann::json, std::string> queryPlanet(const PlanetControl& planet,
                                                                     const nlohmann::json& arguments);
} // namespace derivean::application
