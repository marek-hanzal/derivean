#pragma once

#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-surface-relief/schema/RegionalSurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline const SurfaceVoxelColumn& readRegionalSurfaceColumn(
    const RegionalSurfaceRelief& relief, glm::dvec3 direction) {
    return relief.columns[::derivean::simulation::postImpact::locatePostImpactPlanetRegion({direction.x, direction.y, direction.z})];
}

} // namespace derivean::engine::surfaceExplorer
