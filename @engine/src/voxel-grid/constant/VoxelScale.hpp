#pragma once
#include <cstdint>

namespace derivean::engine::voxelGrid {
inline constexpr std::int64_t VoxelsPerMeter = 8;
inline constexpr double VoxelEdgeMeters = 1.0 / VoxelsPerMeter;
// A streaming region is the recommended unit of work. Explicit boxes need not be region-aligned.
inline constexpr std::int64_t RegionEdgeVoxels = 16;
inline constexpr std::int64_t MaximumBoxEdgeVoxels = 32;
} // namespace derivean::engine::voxelGrid
