#pragma once

#include <cstdint>

namespace derivean::engine::surfaceAnchorSlot {

// Bitmask flags strictly named after general physical mechanisms (zero hardcoded material or geological entity names).
using SurfaceAnchorAvailabilityFlags = std::uint32_t;

inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilityNone = 0U;
inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilityMineralFissureVein = 1U << 0U;
inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilitySurfaceClastScatter = 1U << 1U;
inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilityTalusApronDeposit = 1U << 2U;
inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilityOverhangUndercutAlcove = 1U << 3U;
inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilityNaturalSpanArch = 1U << 4U;
inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilityDissolutionCavityEntrance = 1U << 5U;
inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilityCascadeDropLip = 1U << 6U;
inline constexpr SurfaceAnchorAvailabilityFlags surfaceAnchorAvailabilityOutcropBenchLedge = 1U << 7U;

} // namespace derivean::engine::surfaceAnchorSlot
