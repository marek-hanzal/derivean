#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

namespace derivean::engine::surfaceExplorer {

// Surface voxels have the same edge length (1 / surfaceCellsPerMeter) along each axis of the finest grid.
inline constexpr int surfaceVoxelLayersPerMeter = surfaceCellsPerMeter;
inline constexpr double surfaceVoxelHeightMeters = surfaceVoxelSizeMeters;

} // namespace derivean::engine::surfaceExplorer
