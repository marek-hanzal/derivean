#pragma once

#include "post-impact-surface-patch/constant/PostImpactPatchLayout.hpp"
#include "surface-drop-fixture/schema/SurfaceDropPlacement.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"
#include "surface-shear-fixture/schema/SurfaceShearPlacement.hpp"
#include "surface-strip-fixture/schema/SurfaceStripPlacement.hpp"

#include <array>
#include <optional>

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceRelief {
    glm::dvec3 east;
    glm::dvec3 up;
    glm::dvec3 south;
    int columnWidthCells;
    SurfaceVoxelColumn reference;
    std::array<SurfaceVoxelColumn, ::derivean::simulation::postImpact::postImpactPatchColumnCount> columns;
    std::optional<SurfaceShearPlacement> shearPlacement{};
    std::optional<SurfaceDropPlacement> dropPlacement{};
    std::optional<SurfaceStripPlacement> stripPlacement{};
};

} // namespace derivean::engine::surfaceExplorer
