#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Planet-centered positions and radii, all expressed in units of planet radius.
struct alignas(16) EclipseGeometry {
    glm::vec4 sunCenterAndRadius{};
    glm::vec4 moonCenterAndRadius{};
};

static_assert(sizeof(EclipseGeometry) == 32U);

} // namespace derivean::render::world
