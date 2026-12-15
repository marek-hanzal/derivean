#pragma once

#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Local active 3D surface-flow patch resolution: 128 x 128 cells at 2.0 m spacing = 256 m x 256 m.
inline constexpr std::uint32_t defaultLocalFlowGridSideCells = 128U;
inline constexpr double defaultLocalFlowCellSpacingMeters = 2.0;
inline constexpr double defaultLocalFlowEdgeBlendMarginMeters = 24.0;
inline constexpr double defaultLocalFlowRecenterDistanceMeters = 88.0;
inline constexpr double defaultLocalFlowMaximumSubstepSeconds = 0.05;
inline constexpr std::uint32_t defaultLocalFlowOpenBoundaryWidthCells = 4U;

} // namespace derivean::engine::surfaceFlowPatch
