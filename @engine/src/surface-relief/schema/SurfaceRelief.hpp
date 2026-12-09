#pragma once

#include "post-impact-surface-patch/constant/PostImpactPatchLayout.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <array>

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceRelief {
    glm::dvec3 east;
    glm::dvec3 up;
    glm::dvec3 south;
    int columnWidthCells;
    SurfaceVoxelColumn reference;
    std::array<SurfaceVoxelColumn, ::derivean::simulation::postImpact::postImpactPatchColumnCount> columns;
};

} // namespace derivean::engine::surfaceExplorer
