#pragma once

#include "planet/service/PlanetControl.hpp"

#include <expected>
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::application {

[[nodiscard]] PlanetControl::Result handleEnterSurfaceMcp(PlanetControl& planet, const nlohmann::json& arguments);
[[nodiscard]] PlanetControl::Result handleMoveSurfaceMcp(PlanetControl& planet, const nlohmann::json& arguments);
[[nodiscard]] std::expected<nlohmann::json, std::string> handleInspectSurfacePointMcp(PlanetControl& planet,
                                                                                      const nlohmann::json& arguments);
[[nodiscard]] nlohmann::json describeSurfaceStateMcp(
    const PlanetControl& planet, const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot);

} // namespace derivean::application
