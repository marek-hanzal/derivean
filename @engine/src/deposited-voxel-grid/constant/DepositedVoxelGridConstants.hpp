#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::depositedVoxelGrid {

inline constexpr double depositedVoxelCellsPerMeter = 4.0;
inline constexpr double depositedVoxelCellSizeMeters = 0.25;
inline constexpr std::uint32_t invalidDepositedVoxelColumnIndex = 0xFFFFFFFFU;
inline constexpr std::int32_t depositedVoxelBlockCellsPerSide = 32;
inline constexpr std::size_t depositedVoxelPatchHistoryRecordsPerPage = 64U;
inline constexpr float maximumDepositedColumnHeightMeters = 64.0f;

} // namespace derivean::engine::depositedVoxelGrid
