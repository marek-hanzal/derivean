#pragma once

#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Local active 3D surface-flow patch resolution: 128 x 128 cells at 2.0 m spacing = 256 m x 256 m.
inline constexpr std::uint32_t defaultLocalFlowGridSideCells = 128U;
inline constexpr double defaultLocalFlowCellSpacingMeters = 2.0;
inline constexpr double defaultLocalFlowEdgeBlendMarginMeters = 44.0;
inline constexpr double defaultLocalFlowRecenterDistanceMeters = 64.0;
inline constexpr double defaultLocalFlowMaximumSubstepSeconds = 0.05;
inline constexpr std::uint32_t defaultLocalFlowOpenBoundaryWidthCells = 4U;
// Maximum offshore mobile magma depth [m] in deep molten regions and silicate rock conduction skin [m]
// (gives realistic basaltic rock conductance k / d_skin ~ 4 / 0.20 = 20 W/(m^2*K)).
inline constexpr double defaultLocalFlowMaximumOceanDepthMeters = 20.0;
inline constexpr double defaultLocalFlowRockConductionSkinMeters = 0.20;
// Free-surface basaltic lava lock-up melt fraction aligned across solidificationLockLiquidFraction (0.15).
inline constexpr double defaultLocalFlowSurfacePercolationThreshold = 0.10;

} // namespace derivean::engine::surfaceFlowPatch
