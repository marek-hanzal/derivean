#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceSkyUniforms {
    glm::vec4 worldLookAndExposure;
    // xyz: screen right basis vector, w: physical dark-adapted lunar display irradiance scale for night clouds.
    glm::vec4 worldRight;
    // xyz: screen up basis vector, w: lunar eclipse umbra depth in [0.0, 1.0] for umbral coppery-red cloud tint.
    glm::vec4 worldUp;
    glm::vec4 observerPositionMeters;
    glm::vec4 atmosphericShellParameters;
    SpaceSkyLayout layout;
    AtmosphericOpticalUniforms atmosphericOptics{};
};

static_assert(sizeof(PlanetSurfaceSkyUniforms) == 944U);

} // namespace derivean::render::world
