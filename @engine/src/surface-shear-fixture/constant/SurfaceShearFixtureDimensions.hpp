#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-voxel-box/constant/SurfaceFixtureLayerHeight.hpp"

namespace derivean::engine::surfaceExplorer {

// One of the two bonded voxels sits above a row of three liquid voxels.
inline constexpr double shearSpecimenWidthMeters = 1.0 / surfaceCellsPerMeter;
inline constexpr double shearSpecimenHeightMeters = surfaceFixtureLayerHeightMeters;
inline constexpr int shearCarrierCellCount = 3;
inline constexpr int shearSpecimenCellCount = 2;
inline constexpr double shearCarrierLengthMeters = shearCarrierCellCount * shearSpecimenWidthMeters;

} // namespace derivean::engine::surfaceExplorer
