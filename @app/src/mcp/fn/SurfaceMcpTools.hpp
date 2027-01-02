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

[[nodiscard]] engine::planetRun::CommandResult handleEnterSurfaceMcp(PlanetControl& planet,
                                                                     const nlohmann::json& arguments);
[[nodiscard]] engine::planetRun::CommandResult handleMoveSurfaceMcp(PlanetControl& planet,
                                                                    const nlohmann::json& arguments);
[[nodiscard]] std::expected<nlohmann::json, std::string> handleInspectSurfacePointMcp(PlanetControl& planet,
                                                                                      const nlohmann::json& arguments);
[[nodiscard]] nlohmann::json describeSurfaceStateMcp(
    const PlanetControl& planet, const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot);

} // namespace derivean::application
