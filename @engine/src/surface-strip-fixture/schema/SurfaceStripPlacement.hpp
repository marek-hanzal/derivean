#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceStripPlacement {
    glm::ivec2 firstStripCell;
    int blockBaseLayer;
};

} // namespace derivean::engine::surfaceExplorer
