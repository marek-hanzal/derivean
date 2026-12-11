#pragma once

#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

#include <cmath>

namespace derivean::application {

[[nodiscard]] inline engine::surfaceExplorer::SurfaceExplorer buildSurfaceSpawn(
    const simulation::sphere::VoronoiSphereGrid* authoritativeGrid = nullptr) {
    // Start on the sunlit hemisphere, snapped to the nearest authoritative Voronoi cell center when available.
    const simulation::math::Vector3Double referenceSunlitDirection{-std::sqrt(3.0) / 2.0, 0.5, 0.0};
    if (authoritativeGrid != nullptr && authoritativeGrid->totalCellCount > 0U) {
        const std::uint32_t cellIndex =
            simulation::sphere::locateVoronoiCell(*authoritativeGrid, referenceSunlitDirection);
        const auto direction = authoritativeGrid->cellDirections[cellIndex];
        return engine::surfaceExplorer::placeSurfaceExplorer(
            {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    }
    return engine::surfaceExplorer::placeSurfaceExplorer({referenceSunlitDirection.coordinateX,
                                                          referenceSunlitDirection.coordinateY,
                                                          referenceSunlitDirection.coordinateZ});
}

} // namespace derivean::application
