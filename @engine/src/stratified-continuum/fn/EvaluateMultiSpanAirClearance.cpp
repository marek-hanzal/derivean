#include "stratified-continuum/fn/EvaluateMultiSpanAirClearance.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::stratifiedContinuum {

namespace {

struct ColumnAirInterval {
    double floorElevationMeters = 0.0;
    double ceilingElevationMeters = std::numeric_limits<double>::infinity();
    bool hasFloor = false;
    bool hasCeiling = false;
    std::uint32_t intervalIndex = 0U;
};

[[nodiscard]] ColumnAirInterval makeAirInterval(std::span<const StratifiedColumnSpan> columnSpans,
                                                std::size_t intervalIndex, double basalFloorElevationMeters) noexcept {
    if (columnSpans.empty()) {
        return {basalFloorElevationMeters, std::numeric_limits<double>::infinity(), true, false, 0U};
    }
    const bool hasBasalGap =
        columnSpans.front().bottomElevationMeters > basalFloorElevationMeters + verticalContactToleranceMeters;
    if (intervalIndex == 0U && hasBasalGap) {
        return {basalFloorElevationMeters, columnSpans.front().bottomElevationMeters, true, true, 0U};
    }
    const std::size_t lowerSpanIndex = intervalIndex - (hasBasalGap ? 1U : 0U);
    const bool hasCeiling = (lowerSpanIndex + 1U < columnSpans.size());
    const double ceilingElevation =
        hasCeiling ? columnSpans[lowerSpanIndex + 1U].bottomElevationMeters : std::numeric_limits<double>::infinity();
    return {columnSpans[lowerSpanIndex].topElevationMeters, ceilingElevation, true, hasCeiling,
            static_cast<std::uint32_t>(intervalIndex)};
}

[[nodiscard]] MultiSpanAirClearanceResult populateClearanceResult(const ColumnAirInterval& interval,
                                                                  double highestSolidRoofElevationMeters,
                                                                  bool insideUnobstructedAirGap) noexcept {
    return MultiSpanAirClearanceResult{
        .isInsideUnobstructedAirGap = insideUnobstructedAirGap,
        .isUnderOverhangOrArch = interval.hasCeiling,
        .hasFloorBelow = interval.hasFloor,
        .hasCeilingAbove = interval.hasCeiling,
        .localFloorElevationMeters = interval.floorElevationMeters,
        .localCeilingElevationMeters = interval.ceilingElevationMeters,
        .availableClearanceMeters = interval.hasCeiling
                                        ? (interval.ceilingElevationMeters - interval.floorElevationMeters)
                                        : std::numeric_limits<double>::infinity(),
        .highestSolidRoofElevationMeters = highestSolidRoofElevationMeters,
        .airIntervalIndex = interval.intervalIndex,
    };
}

} // namespace

MultiSpanAirClearanceResult evaluateMultiSpanColumnAirClearance(std::span<const StratifiedColumnSpan> columnSpans,
                                                                double queryElevationMeters,
                                                                double observerHeightMeters,
                                                                double basalFloorElevationMeters) noexcept {
    const double boundedObserverHeight = std::max(0.0, observerHeightMeters);
    const double headElevationMeters = queryElevationMeters + boundedObserverHeight;
    const double highestRoof = columnSpans.empty() ? basalFloorElevationMeters : columnSpans.back().topElevationMeters;

    if (columnSpans.empty()) {
        const ColumnAirInterval openInterval = makeAirInterval(columnSpans, 0U, basalFloorElevationMeters);
        const bool aboveFloor = queryElevationMeters >= basalFloorElevationMeters - verticalContactToleranceMeters;
        return populateClearanceResult(openInterval, highestRoof, aboveFloor);
    }

    const bool hasBasalGap =
        columnSpans.front().bottomElevationMeters > basalFloorElevationMeters + verticalContactToleranceMeters;
    const std::size_t totalIntervalCount = columnSpans.size() + (hasBasalGap ? 1U : 0U);

    // First pass: check whether [queryElevationMeters, headElevationMeters] lies cleanly inside any open air interval.
    for (std::size_t intervalIndex = 0U; intervalIndex < totalIntervalCount; ++intervalIndex) {
        const ColumnAirInterval interval = makeAirInterval(columnSpans, intervalIndex, basalFloorElevationMeters);
        const double clearanceHeightMeters = interval.hasCeiling
                                                 ? (interval.ceilingElevationMeters - interval.floorElevationMeters)
                                                 : std::numeric_limits<double>::infinity();
        if (clearanceHeightMeters <= verticalContactToleranceMeters) {
            continue;
        }
        const bool aboveFloor = queryElevationMeters >= interval.floorElevationMeters - verticalContactToleranceMeters;
        const bool belowCeiling = !interval.hasCeiling || (headElevationMeters <= interval.ceilingElevationMeters +
                                                                                      verticalContactToleranceMeters);
        if (aboveFloor && belowCeiling) {
            return populateClearanceResult(interval, highestRoof, true);
        }
    }

    // Second pass: observer overlaps a solid boundary or ceiling; select the nearest viable air interval
    // matching the observer's elevation without blindly snapping up to highestSolidRoofElevationMeters.
    double bestDistanceMeters = std::numeric_limits<double>::infinity();
    ColumnAirInterval selectedInterval =
        makeAirInterval(columnSpans, totalIntervalCount - 1U, basalFloorElevationMeters);
    for (std::size_t intervalIndex = 0U; intervalIndex < totalIntervalCount; ++intervalIndex) {
        const ColumnAirInterval interval = makeAirInterval(columnSpans, intervalIndex, basalFloorElevationMeters);
        const double clearanceHeightMeters = interval.hasCeiling
                                                 ? (interval.ceilingElevationMeters - interval.floorElevationMeters)
                                                 : std::numeric_limits<double>::infinity();
        if (clearanceHeightMeters < boundedObserverHeight - verticalContactToleranceMeters) {
            continue;
        }
        double distanceToIntervalMeters = 0.0;
        if (queryElevationMeters < interval.floorElevationMeters) {
            distanceToIntervalMeters = interval.floorElevationMeters - queryElevationMeters;
        } else if (interval.hasCeiling && headElevationMeters > interval.ceilingElevationMeters) {
            distanceToIntervalMeters = headElevationMeters - interval.ceilingElevationMeters;
        }
        if (distanceToIntervalMeters < bestDistanceMeters) {
            bestDistanceMeters = distanceToIntervalMeters;
            selectedInterval = interval;
        }
    }

    return populateClearanceResult(selectedInterval, highestRoof, false);
}

MultiSpanAirClearanceResult evaluateMultiSpanVerticalSupportAndClearance(
    const StratifiedMatterVolume& volume, double eastMeters, double northMeters, double queryElevationMeters,
    double observerHeightMeters, double observerClearanceRadiusMeters) noexcept {
    if (volume.columnCountEast == 0U || volume.columnCountNorth == 0U || volume.columnSpacingMeters <= 0.0) {
        return evaluateMultiSpanColumnAirClearance({}, queryElevationMeters, observerHeightMeters,
                                                   volume.basalElevationMeters);
    }

    const double spacingMeters = volume.columnSpacingMeters;
    const double boundedRadius = std::max(0.0, observerClearanceRadiusMeters);
    const double localEast = (eastMeters - volume.originEastMeters) / spacingMeters;
    const double localNorth = (northMeters - volume.originNorthMeters) / spacingMeters;
    const double radiusCells = boundedRadius / spacingMeters;
    const auto clampIndex = [](double coordinate, std::uint32_t count) noexcept {
        return std::clamp<std::int64_t>(static_cast<std::int64_t>(std::floor(coordinate)), 0,
                                        static_cast<std::int64_t>(count - 1U));
    };
    const std::int64_t minimumEastIndex = clampIndex(localEast - radiusCells, volume.columnCountEast);
    const std::int64_t maximumEastIndex = clampIndex(localEast + radiusCells, volume.columnCountEast);
    const std::int64_t minimumNorthIndex = clampIndex(localNorth - radiusCells, volume.columnCountNorth);
    const std::int64_t maximumNorthIndex = clampIndex(localNorth + radiusCells, volume.columnCountNorth);

    MultiSpanAirClearanceResult aggregated{};
    aggregated.isInsideUnobstructedAirGap = true;
    aggregated.localFloorElevationMeters = -std::numeric_limits<double>::infinity();
    aggregated.localCeilingElevationMeters = std::numeric_limits<double>::infinity();
    aggregated.highestSolidRoofElevationMeters = -std::numeric_limits<double>::infinity();
    bool visitedAnyColumn = false;

    for (std::int64_t northIndex = minimumNorthIndex; northIndex <= maximumNorthIndex; ++northIndex) {
        for (std::int64_t eastIndex = minimumEastIndex; eastIndex <= maximumEastIndex; ++eastIndex) {
            const double cellCenterEast =
                volume.originEastMeters + (static_cast<double>(eastIndex) + 0.5) * spacingMeters;
            const double cellCenterNorth =
                volume.originNorthMeters + (static_cast<double>(northIndex) + 0.5) * spacingMeters;
            const double nearestEast =
                std::clamp(eastMeters, cellCenterEast - 0.5 * spacingMeters, cellCenterEast + 0.5 * spacingMeters);
            const double nearestNorth =
                std::clamp(northMeters, cellCenterNorth - 0.5 * spacingMeters, cellCenterNorth + 0.5 * spacingMeters);
            const double horizontalDistance = std::hypot(eastMeters - nearestEast, northMeters - nearestNorth);
            if (visitedAnyColumn && horizontalDistance > boundedRadius + 1.0e-9) {
                continue;
            }
            const MultiSpanAirClearanceResult columnResult = evaluateMultiSpanColumnAirClearance(
                getColumnSpans(volume, static_cast<std::uint32_t>(eastIndex), static_cast<std::uint32_t>(northIndex)),
                queryElevationMeters, observerHeightMeters, volume.basalElevationMeters);
            visitedAnyColumn = true;
            aggregated.isInsideUnobstructedAirGap =
                aggregated.isInsideUnobstructedAirGap && columnResult.isInsideUnobstructedAirGap;
            aggregated.hasFloorBelow = aggregated.hasFloorBelow || columnResult.hasFloorBelow;
            aggregated.hasCeilingAbove = aggregated.hasCeilingAbove || columnResult.hasCeilingAbove;
            aggregated.isUnderOverhangOrArch = aggregated.isUnderOverhangOrArch || columnResult.isUnderOverhangOrArch;
            aggregated.localFloorElevationMeters =
                std::max(aggregated.localFloorElevationMeters, columnResult.localFloorElevationMeters);
            if (columnResult.hasCeilingAbove) {
                aggregated.localCeilingElevationMeters =
                    std::min(aggregated.localCeilingElevationMeters, columnResult.localCeilingElevationMeters);
            }
            aggregated.highestSolidRoofElevationMeters =
                std::max(aggregated.highestSolidRoofElevationMeters, columnResult.highestSolidRoofElevationMeters);
            aggregated.airIntervalIndex = columnResult.airIntervalIndex;
        }
    }

    if (!visitedAnyColumn) {
        return evaluateMultiSpanColumnAirClearance({}, queryElevationMeters, observerHeightMeters,
                                                   volume.basalElevationMeters);
    }
    aggregated.availableClearanceMeters =
        aggregated.hasCeilingAbove
            ? std::max(0.0, aggregated.localCeilingElevationMeters - aggregated.localFloorElevationMeters)
            : std::numeric_limits<double>::infinity();
    const double boundedHeight = std::max(0.0, observerHeightMeters);
    if (queryElevationMeters < aggregated.localFloorElevationMeters - verticalContactToleranceMeters ||
        (aggregated.hasCeilingAbove && queryElevationMeters + boundedHeight >
                                           aggregated.localCeilingElevationMeters + verticalContactToleranceMeters)) {
        aggregated.isInsideUnobstructedAirGap = false;
    }
    return aggregated;
}

double resolveMultiSpanWalkAndFlyElevationMeters(const MultiSpanAirClearanceResult& clearance,
                                                 double desiredElevationMeters, double observerHeightMeters,
                                                 bool isFlyingMode, double minimumFloorClearanceMeters,
                                                 double minimumCeilingClearanceMeters) noexcept {
    const double boundedHeight = std::max(0.0, observerHeightMeters);
    const double floorBound =
        clearance.localFloorElevationMeters + (isFlyingMode ? std::max(0.0, minimumFloorClearanceMeters) : 0.0);
    if (!isFlyingMode) {
        if (clearance.hasCeilingAbove) {
            const double maximumFeetElevation =
                std::max(clearance.localFloorElevationMeters, clearance.localCeilingElevationMeters - boundedHeight -
                                                                  std::max(0.0, minimumCeilingClearanceMeters));
            return std::min(clearance.localFloorElevationMeters, maximumFeetElevation);
        }
        return clearance.localFloorElevationMeters;
    }

    if (clearance.hasCeilingAbove) {
        const double ceilingFeetBound =
            clearance.localCeilingElevationMeters - boundedHeight - std::max(0.0, minimumCeilingClearanceMeters);
        if (ceilingFeetBound <= floorBound) {
            return 0.5 * (clearance.localFloorElevationMeters +
                          std::max(clearance.localFloorElevationMeters,
                                   clearance.localCeilingElevationMeters - boundedHeight));
        }
        return std::clamp(desiredElevationMeters, floorBound, ceilingFeetBound);
    }
    return std::max(desiredElevationMeters, floorBound);
}

} // namespace derivean::engine::stratifiedContinuum
