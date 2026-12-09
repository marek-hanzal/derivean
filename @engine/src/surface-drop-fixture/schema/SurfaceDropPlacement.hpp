#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceDropPlacement {
    glm::ivec2 fallingCell;
    int blockBaseLayer;
};

} // namespace derivean::engine::surfaceExplorer
