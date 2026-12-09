#pragma once

#include "planet-event/schema/PlanetEvent.hpp"

#include <glm/vec2.hpp>
#include <vector>

namespace derivean::application {

struct PlanetEventCluster {
    glm::vec2 position;
    std::vector<const engine::planetEvent::PlanetEvent*> events;
};

} // namespace derivean::application
