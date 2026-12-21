#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceSkyUniforms {
    glm::vec4 worldLookAndExposure;
    glm::vec4 worldRight;
    glm::vec4 worldUp;
    glm::vec4 observerPositionMeters;
    glm::vec4 atmosphericShellParameters;
    SpaceSkyLayout layout;
    AtmosphericOpticalUniforms atmosphericOptics{};
};

static_assert(sizeof(PlanetSurfaceSkyUniforms) == 832U);

} // namespace derivean::render::world
