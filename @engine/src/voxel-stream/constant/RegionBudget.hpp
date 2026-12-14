#pragma once
#include <cstddef>

namespace derivean::engine::voxelStream {
// A four metre view across three axes can touch as many as five regions on an oriented world axis.
inline constexpr std::size_t maximumRequestedRegions = 125;
inline constexpr std::size_t maximumAheadRegions = 32;
inline constexpr std::size_t maximumCachedRegions = maximumRequestedRegions + maximumAheadRegions;
inline constexpr std::size_t maximumGeometryBytes = 128 * 1024 * 1024;
} // namespace derivean::engine::voxelStream
