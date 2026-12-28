#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <span>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct ResolvedAirInterval {
    double floorElevationMeters = 0.0;
    double ceilingElevationMeters = std::numeric_limits<double>::infinity();
    std::size_t insertionIndex = 0U;
    std::size_t floorSpanLocalIndex = 0U;
    bool hasFloorSpan = false;
};

template <typename Visitor>
void forEachUnobstructedAirInterval(std::span<const stratifiedContinuum::StratifiedColumnSpan> columnSpans,
                                    double basalElevationMeters, Visitor&& visitor) noexcept {
    if (columnSpans.empty()) {
        visitor(ResolvedAirInterval{
            .floorElevationMeters = basalElevationMeters,
            .ceilingElevationMeters = std::numeric_limits<double>::infinity(),
            .insertionIndex = 0U,
            .floorSpanLocalIndex = 0U,
            .hasFloorSpan = false,
        });
        return;
    }
    if (columnSpans.front().bottomElevationMeters >
        basalElevationMeters + stratifiedContinuum::minimumSpanThicknessMeters) {
        visitor(ResolvedAirInterval{
            .floorElevationMeters = basalElevationMeters,
            .ceilingElevationMeters = columnSpans.front().bottomElevationMeters,
            .insertionIndex = 0U,
            .floorSpanLocalIndex = 0U,
            .hasFloorSpan = false,
        });
    }
    for (std::size_t localIndex = 0U; localIndex < columnSpans.size(); ++localIndex) {
        const double floorMeters = columnSpans[localIndex].topElevationMeters;
        const double ceilingMeters = (localIndex + 1U < columnSpans.size())
                                         ? columnSpans[localIndex + 1U].bottomElevationMeters
                                         : std::numeric_limits<double>::infinity();
        if (ceilingMeters > floorMeters + stratifiedContinuum::minimumSpanThicknessMeters) {
            visitor(ResolvedAirInterval{
                .floorElevationMeters = floorMeters,
                .ceilingElevationMeters = ceilingMeters,
                .insertionIndex = localIndex + 1U,
                .floorSpanLocalIndex = localIndex,
                .hasFloorSpan = true,
            });
        }
    }
}

[[nodiscard]] inline ResolvedAirInterval makeTopOpenSkyAirInterval(
    std::span<const stratifiedContinuum::StratifiedColumnSpan> columnSpans, double basalElevationMeters) noexcept {
    if (columnSpans.empty()) {
        return ResolvedAirInterval{
            .floorElevationMeters = basalElevationMeters,
            .ceilingElevationMeters = std::numeric_limits<double>::infinity(),
            .insertionIndex = 0U,
            .floorSpanLocalIndex = 0U,
            .hasFloorSpan = false,
        };
    }
    return ResolvedAirInterval{
        .floorElevationMeters = columnSpans.back().topElevationMeters,
        .ceilingElevationMeters = std::numeric_limits<double>::infinity(),
        .insertionIndex = columnSpans.size(),
        .floorSpanLocalIndex = columnSpans.size() - 1U,
        .hasFloorSpan = true,
    };
}

// Resolves the unobstructed air interval whose floor is closest to referenceFloorElevationMeters,
// preserving sub-arch channels beneath overhangs while keeping plateau flows on open-sky surfaces.
[[nodiscard]] inline ResolvedAirInterval resolveColumnClosestAirInterval(
    std::span<const stratifiedContinuum::StratifiedColumnSpan> columnSpans, double basalElevationMeters,
    double referenceFloorElevationMeters) noexcept {
    const ResolvedAirInterval topInterval = makeTopOpenSkyAirInterval(columnSpans, basalElevationMeters);
    if (!std::isfinite(referenceFloorElevationMeters)) {
        return topInterval;
    }
    ResolvedAirInterval bestInterval = topInterval;
    double bestDistance = std::numeric_limits<double>::infinity();
    forEachUnobstructedAirInterval(
        columnSpans, basalElevationMeters, [&](const ResolvedAirInterval& interval) noexcept {
            const double distance = std::abs(interval.floorElevationMeters - referenceFloorElevationMeters);
            if (distance < bestDistance ||
                (distance == bestDistance && interval.floorElevationMeters > bestInterval.floorElevationMeters)) {
                bestDistance = distance;
                bestInterval = interval;
            }
        });
    return bestInterval;
}

// Finds the unobstructed air interval reachable laterally by a gravity-driven landslide parcel approaching
// at approachElevationMeters: picks the highest passable floor <= approach whose ceiling clears approach,
// or else the lowest barrier floor > approach (e.g. an opposing bank or solid arch deck wall) that arrests flow.
[[nodiscard]] inline ResolvedAirInterval findReachableLandingAirInterval(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::size_t columnIndex,
    double approachElevationMeters) noexcept {
    if (columnIndex + 1U >= volume.columnSpanOffsets.size()) {
        return ResolvedAirInterval{.floorElevationMeters = volume.basalElevationMeters};
    }
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    const std::span<const stratifiedContinuum::StratifiedColumnSpan> columnSpans(
        volume.spans.data() + beginOffset,
        (endOffset >= beginOffset && endOffset <= volume.spans.size()) ? (endOffset - beginOffset) : 0U);
    if (!std::isfinite(approachElevationMeters)) {
        return makeTopOpenSkyAirInterval(columnSpans, volume.basalElevationMeters);
    }

    bool foundPassableBelow = false;
    ResolvedAirInterval bestPassableBelow{};
    bool foundBarrierAbove = false;
    ResolvedAirInterval lowestBarrierAbove{};

    forEachUnobstructedAirInterval(
        columnSpans, volume.basalElevationMeters, [&](const ResolvedAirInterval& interval) noexcept {
            const bool clearsCeiling = interval.ceilingElevationMeters >
                                       approachElevationMeters + stratifiedContinuum::minimumSpanThicknessMeters;
            if (clearsCeiling &&
                interval.floorElevationMeters <= approachElevationMeters + minimumLandslideRunoutDropMeters) {
                if (!foundPassableBelow || interval.floorElevationMeters > bestPassableBelow.floorElevationMeters) {
                    foundPassableBelow = true;
                    bestPassableBelow = interval;
                }
                return;
            }
            if (interval.floorElevationMeters > approachElevationMeters + minimumLandslideRunoutDropMeters) {
                if (!foundBarrierAbove || interval.floorElevationMeters < lowestBarrierAbove.floorElevationMeters) {
                    foundBarrierAbove = true;
                    lowestBarrierAbove = interval;
                }
            }
        });

    if (foundPassableBelow) {
        return bestPassableBelow;
    }
    if (foundBarrierAbove) {
        return lowestBarrierAbove;
    }
    return makeTopOpenSkyAirInterval(columnSpans, volume.basalElevationMeters);
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
