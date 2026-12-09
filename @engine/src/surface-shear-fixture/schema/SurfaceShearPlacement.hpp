#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceShearPlacement {
    glm::ivec2 initialDrivenCell;
    int carrierOffsetCells;
    int drivenOffsetCells;
    int followerOffsetCells;
};

} // namespace derivean::engine::surfaceExplorer
