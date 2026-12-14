#pragma once
#include "planet/service/PlanetControl.hpp"
#include <memory>
#include <nlohmann/json.hpp>

namespace derivean::application {
[[nodiscard]] PlanetControl::Result editPlanetView(PlanetControl& planet, const nlohmann::json& arguments,
                                                   const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot);
[[nodiscard]] std::expected<nlohmann::json, std::string> queryPlanet(const PlanetControl& planet,
                                                                     const nlohmann::json& arguments);
} // namespace derivean::application
