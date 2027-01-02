#pragma once

#include "planet-run/fn/CheckConfiguration.hpp"

#include <expected>
#include <memory>
#include <nlohmann/json_fwd.hpp>
#include <string>

namespace derivean::engine::planetRun {
struct Snapshot;
} // namespace derivean::engine::planetRun

namespace derivean::application {

class PlanetControl;

[[nodiscard]] engine::planetRun::CommandResult editPlanetView(
    PlanetControl& planet, const nlohmann::json& arguments,
    const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot);
[[nodiscard]] std::expected<nlohmann::json, std::string> queryPlanet(const PlanetControl& planet,
                                                                     const nlohmann::json& arguments);

} // namespace derivean::application
