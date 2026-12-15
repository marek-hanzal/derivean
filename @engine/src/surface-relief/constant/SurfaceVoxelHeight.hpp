#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

namespace derivean::engine::surfaceExplorer {

// Surface voxels have the same edge length (0.125 m) along each axis of the finest grid.
inline constexpr int surfaceVoxelLayersPerMeter = surfaceCellsPerMeter;
inline constexpr double surfaceVoxelHeightMeters = 1.0 / surfaceVoxelLayersPerMeter;

} // namespace derivean::engine::surfaceExplorer
