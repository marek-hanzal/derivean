#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "regional-lid-deformation/schema/RegionalLidDeformation.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <array>
#include <optional>

namespace derivean::engine::surfaceExplorer {

struct RegionalSurfaceRelief {
    std::array<SurfaceVoxelColumn, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> columns;
    std::optional<std::array<RegionalLidDeformation, 2>> lidDeformations;
};

} // namespace derivean::engine::surfaceExplorer
