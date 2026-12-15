#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Local active 3D surface-flow tile resolution: 128 x 128 cells at 2.0 m spacing = 256 m x 256 m.
inline constexpr std::uint32_t defaultLocalFlowGridSideCells = 128U;
inline constexpr double defaultLocalFlowCellSpacingMeters = 2.0;
inline constexpr double defaultLocalFlowEdgeBlendMarginMeters = 44.0;
// Fixed world-space cube-sphere tile stride [m] and switch hysteresis radius [m].
// Maximum distance from any point to its canonical tile center is sqrt(2) * (96 / 2) ~ 67.9 m,
// strictly inside the 84 m unblended interior disc (128 m half-extent - 44 m C^2 blend margin).
inline constexpr double defaultLocalFlowWorldTileStrideMeters = 96.0;
inline constexpr double defaultLocalFlowTileSwitchDistanceMeters = 64.0;
inline constexpr double defaultLocalFlowMaximumSubstepSeconds = 0.05;
inline constexpr std::uint32_t defaultLocalFlowOpenBoundaryWidthCells = 4U;
inline constexpr double defaultLocalFlowOpenBoundaryBaseRelaxationPerSecond = 1.0;
inline constexpr double defaultLocalFlowOpenBoundaryMinimumDepthMeters = 0.5;
// Shallow-water hydrostatic free-surface layer depth budget [m]: H / L = 16 / 256 = 1 / 16 << 1
// (Casulli 1990). Never exceeds a column's authoritative liquid volume per surface area V_liq / A_surf.
inline constexpr double defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters = 16.0;
// Deterministic LRU cache limits bounding memory while preserving visited world tiles across movement.
inline constexpr std::size_t defaultLocalFlowMaximumCachedActiveTiles = 16U;
inline constexpr std::size_t defaultLocalFlowMaximumCachedInactiveTiles = 256U;
inline constexpr double defaultLocalFlowMaximumCatchUpSeconds = 30.0;

} // namespace derivean::engine::surfaceFlowPatch
