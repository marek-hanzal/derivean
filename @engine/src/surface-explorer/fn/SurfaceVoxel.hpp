#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

namespace derivean::engine::surfaceExplorer {

// Capture once for a spatial query. The resulting cube contains no player chart coordinates.
[[nodiscard]] inline world::MetricCube captureFootVoxel(const SurfaceExplorer& explorer, const world::WorldGrid& grid,
                                                        double groundElevationMeters) {
    const auto vertical = readSurfaceExplorerView(explorer, grid.planetRadiusMeters).radialUp;
    const auto direction = surfaceDirectionToWorld(explorer, vertical);
    return world::probeCube(grid, {direction.x, direction.y, direction.z},
                            -(groundElevationMeters + explorer.altitudeMeters));
}

} // namespace derivean::engine::surfaceExplorer
