#pragma once

#include "stratified-continuum/schema/MultiSpanAirClearanceResult.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"

#include <span>

namespace derivean::engine::stratifiedContinuum {

// Evaluates unobstructed vertical air intervals [span[k].top, span[k+1].bottom] (or [span.back().top, +inf))
// for a single Multi-Span RLE column at queryElevationMeters for an observer of height observerHeightMeters.
[[nodiscard]] MultiSpanAirClearanceResult evaluateMultiSpanColumnAirClearance(
    std::span<const StratifiedColumnSpan> columnSpans, double queryElevationMeters, double observerHeightMeters,
    double basalFloorElevationMeters) noexcept;

// Evaluates multi-span vertical support and overhead ceiling clearance across all tile columns intersecting
// an observer footprint disk of radius observerClearanceRadiusMeters around (eastMeters, northMeters).
[[nodiscard]] MultiSpanAirClearanceResult evaluateMultiSpanVerticalSupportAndClearance(
    const StratifiedMatterVolume& volume, double eastMeters, double northMeters, double queryElevationMeters,
    double observerHeightMeters, double observerClearanceRadiusMeters) noexcept;

// Resolves WALK grounded floor elevation or FLY altitude-clamped elevation strictly within the observer's
// local air interval [localFloorElevationMeters, localCeilingElevationMeters], guaranteeing smooth traversal
// beneath arches, overhangs, and dissolution chambers without snapping upward to highestSolidRoofElevationMeters.
[[nodiscard]] double resolveMultiSpanWalkAndFlyElevationMeters(const MultiSpanAirClearanceResult& clearance,
                                                               double desiredElevationMeters,
                                                               double observerHeightMeters, bool isFlyingMode,
                                                               double minimumFloorClearanceMeters,
                                                               double minimumCeilingClearanceMeters) noexcept;

} // namespace derivean::engine::stratifiedContinuum
