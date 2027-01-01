#pragma once

#include "surface-anchor-slot/constant/SurfaceAnchorSlotConstants.hpp"
#include "surface-anchor-slot/schema/SurfaceAnchorQueryContext.hpp"
#include "surface-anchor-slot/schema/SurfaceAnchorSlot.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceAnchorSlot {

// Evaluates the world-locked low-frequency natural visual rest weight in [0..1] (high values suppress clutter and
// sculpting so terrains retain calm breathing room).
[[nodiscard]] float evaluateSurfaceAnchorNaturalRestWeight(const core::Vector3Double& surfacePointMeters,
                                                           std::uint64_t planetSeed) noexcept;

// Smooth C^1 cubic radial overlap weight: 1.0 inside coreRadiusMeters, monotonically falling to 0.0 at and beyond
// influenceRadiusMeters (zero hard box boundaries).
[[nodiscard]] float evaluateSurfaceAnchorSmoothOverlapWeight(const SurfaceAnchorSlot& slot,
                                                             const core::Vector3Double& queryPointMeters) noexcept;

// Single-point continuous scale-invariant evaluator producing a canonical SurfaceAnchorSlot for the requested band.
[[nodiscard]] SurfaceAnchorSlot evaluateSurfaceAnchorSlotFieldAtPoint(
    const SurfaceAnchorQueryContext& context,
    SurfaceAnchorSlotScaleBand scaleBand = SurfaceAnchorSlotScaleBand::Medium) noexcept;

// Deterministic flat-list regional generator (zero deep mutable trees, query-order and thread-count independent).
[[nodiscard]] std::vector<SurfaceAnchorSlot> evaluateSurfaceAnchorSlotsForRegion(
    const SurfaceAnchorQueryContext& regionCenterContext, double regionRadiusMeters,
    SurfaceAnchorSlotScaleBand scaleBand = SurfaceAnchorSlotScaleBand::Medium,
    std::uint32_t maximumSlotCount = defaultMaximumSurfaceAnchorSlotsPerQuery);

} // namespace derivean::engine::surfaceAnchorSlot
