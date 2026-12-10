#pragma once

#include "regional-surface-relief/fn/ReadRegionalSurfaceElevation.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

// Sample the adjacent voxel centers in the first row of the chart facing across the seam.
[[nodiscard]] inline double readRegionalLidVoxelStepMeters(const RegionalSurfaceRelief& relief,
                                                           const RegionalLidDeformation& site, double radiusMeters) {
    constexpr double halfCellMeters = 0.5 / surfaceCellsPerMeter;
    const glm::dvec3 row = site.up + (halfCellMeters / radiusMeters) * site.south;
    const glm::dvec3 across = (halfCellMeters / radiusMeters) * site.east;
    const double firstGround = readRegionalSurfaceElevationMeters(relief, glm::normalize(row - across), radiusMeters);
    const double secondGround = readRegionalSurfaceElevationMeters(relief, glm::normalize(row + across), radiusMeters);
    return secondGround - firstGround;
}

} // namespace derivean::engine::surfaceExplorer
