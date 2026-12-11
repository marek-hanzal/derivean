#pragma once

#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render::world {

struct OrbitalGlobePickResult {
    // Position of the visible fragment in the renderer's planet-centered orbital coordinates.
    std::optional<glm::dvec3> position;
};

} // namespace derivean::render::world
