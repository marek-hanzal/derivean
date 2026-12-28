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

    const auto intervalClearanceMeters = [](const ColumnAirInterval& interval) noexcept {
        return interval.hasCeiling ? (interval.ceilingElevationMeters - interval.floorElevationMeters)
                                   : std::numeric_limits<double>::infinity();
    };

    // Pass 1: exact unobstructed containment; Pass 2: local air interval containing queryElevationMeters (e.g. low
    // alcove below observerHeight without snapping to highestSolidRoofElevationMeters); Pass 3: nearest valid interval.
    bool foundContainingInterval = false;
    ColumnAirInterval containingInterval{};
    double bestDistanceMeters = std::numeric_limits<double>::infinity();
    ColumnAirInterval nearestInterval =
        makeAirInterval(columnSpans, totalIntervalCount - 1U, basalFloorElevationMeters);

    for (std::size_t intervalIndex = 0U; intervalIndex < totalIntervalCount; ++intervalIndex) {
        const ColumnAirInterval interval = makeAirInterval(columnSpans, intervalIndex, basalFloorElevationMeters);
        if (intervalClearanceMeters(interval) <= verticalContactToleranceMeters) {
            continue;
        }
        const bool aboveFloor = queryElevationMeters >= interval.floorElevationMeters - verticalContactToleranceMeters;
        const bool queryBelowCeiling =
            !interval.hasCeiling ||
            (queryElevationMeters <= interval.ceilingElevationMeters + verticalContactToleranceMeters);
        const bool headBelowCeiling =
            !interval.hasCeiling ||
            (headElevationMeters <= interval.ceilingElevationMeters + verticalContactToleranceMeters);
        if (aboveFloor && headBelowCeiling) {
            return populateClearanceResult(interval, highestRoof, true);
        }
        if (!foundContainingInterval && aboveFloor && queryBelowCeiling) {
            foundContainingInterval = true;
            containingInterval = interval;
        }
        double distanceToIntervalMeters = 0.0;
        if (queryElevationMeters < interval.floorElevationMeters) {
            distanceToIntervalMeters = interval.floorElevationMeters - queryElevationMeters;
        } else if (interval.hasCeiling && queryElevationMeters > interval.ceilingElevationMeters) {
            distanceToIntervalMeters = queryElevationMeters - interval.ceilingElevationMeters;
        }
        if (distanceToIntervalMeters < bestDistanceMeters) {
            bestDistanceMeters = distanceToIntervalMeters;
            nearestInterval = interval;
        }
    }

    return populateClearanceResult(foundContainingInterval ? containingInterval : nearestInterval, highestRoof, false);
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
    const double boundedHeight = std::max(0.0, observerHeightMeters);
    const double headElevationMeters = queryElevationMeters + boundedHeight;
    const double maximumFootStepMeters = std::min(0.60, 0.45 * std::max(boundedHeight, 0.50));
    const double localEast = (eastMeters - volume.originEastMeters) / spacingMeters;
    const double localNorth = (northMeters - volume.originNorthMeters) / spacingMeters;
    const double radiusCells = boundedRadius / spacingMeters;
    const auto clampIndex = [](double coordinate, std::uint32_t count) noexcept {
        return std::clamp<std::int64_t>(static_cast<std::int64_t>(std::floor(coordinate)), 0,
                                        static_cast<std::int64_t>(count - 1U));
    };

    const std::int64_t centerEastIndex = clampIndex(localEast, volume.columnCountEast);
    const std::int64_t centerNorthIndex = clampIndex(localNorth, volume.columnCountNorth);
    MultiSpanAirClearanceResult aggregated =
        evaluateMultiSpanColumnAirClearance(getColumnSpans(volume, static_cast<std::uint32_t>(centerEastIndex),
                                                           static_cast<std::uint32_t>(centerNorthIndex)),
                                            queryElevationMeters, boundedHeight, volume.basalElevationMeters);

    for (std::int64_t northIndex = clampIndex(localNorth - radiusCells, volume.columnCountNorth);
         northIndex <= clampIndex(localNorth + radiusCells, volume.columnCountNorth); ++northIndex) {
        for (std::int64_t eastIndex = clampIndex(localEast - radiusCells, volume.columnCountEast);
             eastIndex <= clampIndex(localEast + radiusCells, volume.columnCountEast); ++eastIndex) {
            if (eastIndex == centerEastIndex && northIndex == centerNorthIndex) {
                continue;
            }
            const double cellMinimumEast = volume.originEastMeters + static_cast<double>(eastIndex) * spacingMeters;
            const double cellMinimumNorth = volume.originNorthMeters + static_cast<double>(northIndex) * spacingMeters;
            if (std::hypot(eastMeters - std::clamp(eastMeters, cellMinimumEast, cellMinimumEast + spacingMeters),
                           northMeters - std::clamp(northMeters, cellMinimumNorth, cellMinimumNorth + spacingMeters)) >
                boundedRadius + 1.0e-9) {
                continue;
            }

            const auto neighborSpans =
                getColumnSpans(volume, static_cast<std::uint32_t>(eastIndex), static_cast<std::uint32_t>(northIndex));
            if (!neighborSpans.empty()) {
                aggregated.highestSolidRoofElevationMeters =
                    std::max(aggregated.highestSolidRoofElevationMeters, neighborSpans.back().topElevationMeters);
            }

            // Detect lateral wall obstructions (e.g. abutment pillars spanning across the observer's air gap)
            // without snapping localFloorElevationMeters upward onto an overhanging wall roof.
            bool blockedByLateralWall = false;
            for (const StratifiedColumnSpan& solidSpan : neighborSpans) {
                if (solidSpan.bottomElevationMeters < headElevationMeters - verticalContactToleranceMeters &&
                    solidSpan.topElevationMeters > queryElevationMeters + maximumFootStepMeters) {
                    blockedByLateralWall = true;
                    break;
                }
            }
            if (blockedByLateralWall) {
                aggregated.isInsideUnobstructedAirGap = false;
                continue;
            }

            const MultiSpanAirClearanceResult columnResult = evaluateMultiSpanColumnAirClearance(
                neighborSpans, queryElevationMeters, boundedHeight, volume.basalElevationMeters);
            aggregated.isInsideUnobstructedAirGap =
                aggregated.isInsideUnobstructedAirGap && columnResult.isInsideUnobstructedAirGap;
            aggregated.hasFloorBelow = aggregated.hasFloorBelow || columnResult.hasFloorBelow;
            if (columnResult.localFloorElevationMeters <= queryElevationMeters + maximumFootStepMeters &&
                (!aggregated.hasCeilingAbove ||
                 columnResult.localFloorElevationMeters <= aggregated.localCeilingElevationMeters)) {
                aggregated.localFloorElevationMeters =
                    std::max(aggregated.localFloorElevationMeters, columnResult.localFloorElevationMeters);
            }
            if (columnResult.hasCeilingAbove &&
                columnResult.localCeilingElevationMeters >= aggregated.localFloorElevationMeters) {
                aggregated.hasCeilingAbove = true;
                aggregated.isUnderOverhangOrArch = true;
                aggregated.localCeilingElevationMeters =
                    std::min(aggregated.localCeilingElevationMeters, columnResult.localCeilingElevationMeters);
            }
        }
    }

    aggregated.availableClearanceMeters =
        aggregated.hasCeilingAbove
            ? std::max(0.0, aggregated.localCeilingElevationMeters - aggregated.localFloorElevationMeters)
            : std::numeric_limits<double>::infinity();
    if (queryElevationMeters < aggregated.localFloorElevationMeters - verticalContactToleranceMeters ||
        (aggregated.hasCeilingAbove &&
         headElevationMeters > aggregated.localCeilingElevationMeters + verticalContactToleranceMeters)) {
        aggregated.isInsideUnobstructedAirGap = false;
    }
    return aggregated;
}

double resolveMultiSpanWalkAndFlyElevationMeters(const MultiSpanAirClearanceResult& clearance,
                                                 double desiredElevationMeters, double observerHeightMeters,
                                                 bool isFlyingMode, double minimumFloorClearanceMeters,
                                                 double minimumCeilingClearanceMeters) noexcept {
    const double boundedHeight = std::max(0.0, observerHeightMeters);
    if (!isFlyingMode) {
        return clearance.localFloorElevationMeters;
    }

    const double floorBound = clearance.localFloorElevationMeters + std::max(0.0, minimumFloorClearanceMeters);
    if (clearance.hasCeilingAbove) {
        const double maximumHeadFreeElevation =
            std::max(clearance.localFloorElevationMeters, clearance.localCeilingElevationMeters - boundedHeight);
        const double ceilingFeetBound =
            clearance.localCeilingElevationMeters - boundedHeight - std::max(0.0, minimumCeilingClearanceMeters);
        if (ceilingFeetBound < floorBound) {
            return std::clamp(desiredElevationMeters, clearance.localFloorElevationMeters, maximumHeadFreeElevation);
        }
        return std::clamp(desiredElevationMeters, floorBound, ceilingFeetBound);
    }
    return std::max(desiredElevationMeters, floorBound);
}

} // namespace derivean::engine::stratifiedContinuum
