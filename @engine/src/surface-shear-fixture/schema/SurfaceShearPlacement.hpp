#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceShearPlacement {
    glm::ivec2 initialDrivenCell;
    int carrierOffsetCells;
    int specimenOffsetCells;
};

} // namespace derivean::engine::surfaceExplorer
