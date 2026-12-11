#pragma once

#include "camera/schema/CameraState.hpp"
#include "planet-event-cluster/schema/PlanetEventCluster.hpp"

#include <span>

namespace derivean::application {

[[nodiscard]] std::vector<PlanetEventCluster> clusterPlanetEvents(
    std::span<const engine::planetEvent::PlanetEvent* const> events, const engine::camera::CameraState& camera,
    float aspectRatio, glm::vec2 viewportSize, float clusterDistance);

} // namespace derivean::application
