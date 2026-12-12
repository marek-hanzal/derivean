#pragma once

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <cmath>

namespace derivean::application {

[[nodiscard]] inline engine::surfaceExplorer::SurfaceExplorer buildSurfaceSpawn(
    const world::WorldGrid* authoritativeGrid = nullptr) {
    // Start on the sunlit hemisphere, snapped to the containing surface cell center when available.
    const world::Vector3Double referenceSunlitDirection{-std::sqrt(3.0) / 2.0, 0.5, 0.0};
    if (authoritativeGrid != nullptr && authoritativeGrid->totalCellCount > 0U) {
        const std::uint32_t cellIndex = world::locateSurfaceCell(*authoritativeGrid, referenceSunlitDirection);
        const auto direction = authoritativeGrid->cellDirections[cellIndex];
        return engine::surfaceExplorer::placeSurfaceExplorer(
            {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    }
    return engine::surfaceExplorer::placeSurfaceExplorer({referenceSunlitDirection.coordinateX,
                                                          referenceSunlitDirection.coordinateY,
                                                          referenceSunlitDirection.coordinateZ});
}

} // namespace derivean::application
