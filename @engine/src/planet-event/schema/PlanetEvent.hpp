#pragma once

#include "planet-event/schema/PlanetEventKind.hpp"

#include <glm/vec3.hpp>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::engine::planetEvent {

struct PlanetEvent {
    std::string identifier;
    PlanetEventKind kind;
    std::string_view title;
    glm::dvec3 surfaceDirection;
    std::optional<double> occurredAtSeconds;
    std::optional<double> depthMeters;
    double displacementMeters;
    double surfaceVoxelStepMeters;
};

} // namespace derivean::engine::planetEvent
