#pragma once

#include <cstdint>

namespace derivean::engine::voxel {

// Core DeRivean spatial discretization: 1/8 m cubic voxels and 1/16 vertical surface layers.
inline constexpr double voxelSizeMeters = 0.125;
inline constexpr std::int32_t surfaceLayerSubdivisionCount = 16;
inline constexpr double surfaceLayerStepMeters = voxelSizeMeters / static_cast<double>(surfaceLayerSubdivisionCount);

} // namespace derivean::engine::voxel
