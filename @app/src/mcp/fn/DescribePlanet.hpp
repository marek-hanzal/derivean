#pragma once
#include "planet/schema/PlanetFrame.hpp"
#include <nlohmann/json.hpp>

namespace derivean::application {
struct McpTools;

[[nodiscard]] nlohmann::json describePlanet(const engine::planetRun::Status& status,
                                            const engine::planetView::View& view);
[[nodiscard]] nlohmann::json describePlanetFrame(const PlanetFrame& frame);
[[nodiscard]] nlohmann::json describePlanetState(const McpTools& tools);
} // namespace derivean::application
