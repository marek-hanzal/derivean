#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

namespace derivean::engine::surfaceExplorer {

// One solid voxel above a row of three liquid voxels, with an overhang at both ends.
inline constexpr double shearSpecimenWidthMeters = 1.0 / surfaceCellsPerMeter;
inline constexpr double shearSpecimenHeightMeters = surfaceVoxelHeightMeters;
inline constexpr double shearCarrierLengthMeters = 3.0 * shearSpecimenWidthMeters;

} // namespace derivean::engine::surfaceExplorer
