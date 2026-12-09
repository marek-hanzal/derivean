#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) SpaceSkyLayout {
    glm::vec4 sunAnchorAndAngularRadius;
    glm::vec4 moonAnchorAndAngularRadius;
    glm::vec4 galacticAxisCenter;
    glm::vec4 galacticAxisEast;
    glm::vec4 galacticAxisNorth;
};

static_assert(sizeof(SpaceSkyLayout) == 80U);

} // namespace derivean::render::world
