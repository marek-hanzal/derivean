#pragma once
#include "planet-view/schema/Reading.hpp"
#include <nlohmann/json.hpp>

namespace derivean::application {
[[nodiscard]] nlohmann::json coordinates(world::Vector3Double position);
[[nodiscard]] nlohmann::json describeReading(const engine::planetView::Reading& reading);
void addNeighborhoodReadings(nlohmann::json& reply, const engine::planetView::Reading& reading);
} // namespace derivean::application
