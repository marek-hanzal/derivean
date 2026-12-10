#pragma once

#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

#include <cmath>

namespace derivean::application {

[[nodiscard]] inline engine::surfaceExplorer::SurfaceExplorer buildSurfaceSpawn() {
    using namespace simulation::postImpact;
    const auto& grid = postImpactPlanetGrid();
    // Start on the sunlit side at the center of the selected region.
    const auto region = locatePostImpactPlanetRegion({-std::sqrt(3.0) / 2.0, 0.5, 0.0});
    const auto direction = grid.cellDirections[region];
    return engine::surfaceExplorer::placeSurfaceExplorer(
        {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
}

} // namespace derivean::application
