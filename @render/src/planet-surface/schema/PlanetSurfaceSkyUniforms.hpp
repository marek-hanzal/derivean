#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceSkyUniforms {
    glm::vec4 worldLookAndExposure;
    glm::vec4 worldRight;
    glm::vec4 worldUp;
    SpaceSkyLayout layout;
};

static_assert(sizeof(PlanetSurfaceSkyUniforms) == 320U);

} // namespace derivean::render::world
