#pragma once
#include <cstddef>

namespace derivean::engine::voxelStream {
// A four metre view across three axes can touch as many as five regions on an oriented world axis.
inline constexpr std::size_t maximumRequestedRegions = 125;
inline constexpr std::size_t maximumCachedRegions = maximumRequestedRegions + 32;
} // namespace derivean::engine::voxelStream
