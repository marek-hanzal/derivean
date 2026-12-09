#pragma once

#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceRelief {
    glm::dvec3 east;
    glm::dvec3 up;
    glm::dvec3 south;
    int columnWidthCells;
    SurfaceVoxelColumn reference;
    SurfaceVoxelColumn west;
    SurfaceVoxelColumn eastColumn;
};

} // namespace derivean::engine::surfaceExplorer
