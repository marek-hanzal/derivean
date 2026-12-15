#pragma once

#include "planet/service/PlanetControl.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

[[nodiscard]] PlanetControl::Result handleEnterSurfaceMcp(PlanetControl& planet, const nlohmann::json& arguments);
[[nodiscard]] PlanetControl::Result handleMoveSurfaceMcp(PlanetControl& planet, const nlohmann::json& arguments);
[[nodiscard]] nlohmann::json describeSurfaceStateMcp(
    const PlanetControl& planet, const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot);

} // namespace derivean::application
