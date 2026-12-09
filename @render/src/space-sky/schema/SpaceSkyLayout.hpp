#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) SpaceSkyLayout {
    glm::vec4 sunDirectionAndIrradianceScale;
    glm::vec4 moonDirectionAndAngularRadius;
    glm::vec4 moonSunwardDirectionAndIrradianceScale;
    glm::vec4 moonPrimeMeridianDirectionAndDistanceMeters;
    glm::vec4 moonNorthDirectionAndFill;
    glm::vec4 galacticAxisCenter;
    glm::vec4 galacticAxisEast;
    glm::vec4 galacticAxisNorth;
};

static_assert(sizeof(SpaceSkyLayout) == 128U);

} // namespace derivean::render::world
