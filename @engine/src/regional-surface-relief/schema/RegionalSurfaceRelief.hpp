#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <array>

namespace derivean::engine::surfaceExplorer {

struct RegionalSurfaceRelief {
    std::array<SurfaceVoxelColumn, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> columns;
};

} // namespace derivean::engine::surfaceExplorer
