#include "stratified-continuum/fn/InternalSupportPropagationHelpers.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::stratifiedContinuum::detail {

namespace {

template <typename Callback>
void runUnsupportedSpanPass(const StratifiedMatterVolume& volume,
                            const std::vector<StratifiedSpanStressSummary>& summaries, core::WorkQueue* workQueue,
                            Callback&& callback) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
            if (!summaries[spanIndex].isDirectlyGrounded) {
                callback(columnIndex, beginOffset, spanIndex, volume.spans[spanIndex]);
            }
        }
    });
}

[[nodiscard]] bool spanTouchesBelowSpan(std::size_t beginOffset, std::size_t spanIndex,
                                        const StratifiedMatterVolume& volume) noexcept {
    return spanIndex > beginOffset &&
           (volume.spans[spanIndex].bottomElevationMeters <=
            volume.spans[spanIndex - 1U].topElevationMeters + verticalContactToleranceMeters);
}

} // namespace

void propagateDirectionalSupportMetrics(const StratifiedMatterVolume& volume, core::WorkQueue* workQueue,
                                        std::vector<StratifiedSpanStressSummary>& summaries,
                                        std::vector<double>& minimumConnectedSoffitEastOut,
                                        std::vector<double>& minimumConnectedSoffitNorthOut,
                                        std::vector<double>& cantileverMaximumTipDistanceOut) {
    const std::size_t spanCount = volume.spans.size();
    const double spacingMeters = volume.columnSpacingMeters;
    const double infinityMeters = std::numeric_limits<double>::infinity();

    std::array<std::vector<double>, 4U> directionalDistances;
    for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
        directionalDistances[directionIndex].assign(spanCount, infinityMeters);
        for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
            if (summaries[spanIndex].isDirectlyGrounded) {
                directionalDistances[directionIndex][spanIndex] = 0.0;
            }
        }
    }

    const std::uint32_t maximumIterations = volume.columnCountEast + volume.columnCountNorth;
    std::array<std::vector<double>, 4U> nextDistances = directionalDistances;

    for (std::uint32_t iterationIndex = 0U; iterationIndex < maximumIterations; ++iterationIndex) {
        runUnsupportedSpanPass(
            volume, summaries, workQueue,
            [&](std::size_t columnIndex, std::size_t beginOffset, std::size_t spanIndex,
                const StratifiedColumnSpan& span) {
                const bool touchesBelow = spanTouchesBelowSpan(beginOffset, spanIndex, volume);
                for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
                    double shortestDistance = directionalDistances[directionIndex][spanIndex];
                    if (touchesBelow) {
                        shortestDistance =
                            std::min(shortestDistance, directionalDistances[directionIndex][spanIndex - 1U]);
                    }
                    forEachOverlappingNeighborSpan(
                        columnIndex, span, volume, cardinalNeighborOffsets[directionIndex].first,
                        cardinalNeighborOffsets[directionIndex].second,
                        [&](std::size_t neighborSpanIndex, double /*overlapHeightMeters*/) {
                            shortestDistance =
                                std::min(shortestDistance,
                                         directionalDistances[directionIndex][neighborSpanIndex] + spacingMeters);
                        });
                    nextDistances[directionIndex][spanIndex] = shortestDistance;
                }
            });
        bool anyChanged = false;
        for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
            for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
                if (nextDistances[directionIndex][spanIndex] != directionalDistances[directionIndex][spanIndex]) {
                    anyChanged = true;
                }
            }
            directionalDistances[directionIndex].swap(nextDistances[directionIndex]);
        }
        if (!anyChanged) {
            break;
        }
    }

    std::array<std::vector<double>, 4U> cantileverTipDistances;
    for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
        cantileverTipDistances[directionIndex].assign(spanCount, 0.0);
        for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
            if (!summaries[spanIndex].isDirectlyGrounded &&
                std::isfinite(directionalDistances[directionIndex][spanIndex])) {
                cantileverTipDistances[directionIndex][spanIndex] = directionalDistances[directionIndex][spanIndex];
            }
        }
    }

    minimumConnectedSoffitEastOut.assign(spanCount, infinityMeters);
    minimumConnectedSoffitNorthOut.assign(spanCount, infinityMeters);
    for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
        summaries[spanIndex].distanceToGroundedEastNegativeMeters = directionalDistances[0U][spanIndex];
        summaries[spanIndex].distanceToGroundedEastPositiveMeters = directionalDistances[1U][spanIndex];
        summaries[spanIndex].distanceToGroundedNorthNegativeMeters = directionalDistances[2U][spanIndex];
        summaries[spanIndex].distanceToGroundedNorthPositiveMeters = directionalDistances[3U][spanIndex];
        if (!summaries[spanIndex].isDirectlyGrounded) {
            minimumConnectedSoffitEastOut[spanIndex] = volume.spans[spanIndex].bottomElevationMeters;
            minimumConnectedSoffitNorthOut[spanIndex] = volume.spans[spanIndex].bottomElevationMeters;
        }
    }

    std::array<std::vector<double>, 4U> nextTips = cantileverTipDistances;
    std::vector<double> nextSoffitEast = minimumConnectedSoffitEastOut;
    std::vector<double> nextSoffitNorth = minimumConnectedSoffitNorthOut;
    constexpr std::array<std::size_t, 4U> oppositeDirectionIndices{1U, 0U, 3U, 2U};

    for (std::uint32_t iterationIndex = 0U; iterationIndex < maximumIterations; ++iterationIndex) {
        runUnsupportedSpanPass(
            volume, summaries, workQueue,
            [&](std::size_t columnIndex, std::size_t beginOffset, std::size_t spanIndex,
                const StratifiedColumnSpan& span) {
                const bool touchesBelow = spanTouchesBelowSpan(beginOffset, spanIndex, volume);
                for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
                    double maximumTipDistance = cantileverTipDistances[directionIndex][spanIndex];
                    if (touchesBelow) {
                        maximumTipDistance =
                            std::max(maximumTipDistance, cantileverTipDistances[directionIndex][spanIndex - 1U]);
                    }
                    const std::size_t outwardDirection = oppositeDirectionIndices[directionIndex];
                    if (std::isfinite(directionalDistances[directionIndex][spanIndex]) &&
                        !std::isfinite(directionalDistances[outwardDirection][spanIndex])) {
                        forEachOverlappingNeighborSpan(
                            columnIndex, span, volume, cardinalNeighborOffsets[outwardDirection].first,
                            cardinalNeighborOffsets[outwardDirection].second,
                            [&](std::size_t neighborSpanIndex, double /*overlapHeightMeters*/) {
                                if (!summaries[neighborSpanIndex].isDirectlyGrounded &&
                                    !std::isfinite(directionalDistances[outwardDirection][neighborSpanIndex])) {
                                    maximumTipDistance = std::max(
                                        maximumTipDistance, cantileverTipDistances[directionIndex][neighborSpanIndex]);
                                }
                            });
                    }
                    nextTips[directionIndex][spanIndex] = maximumTipDistance;
                }

                const auto propagateAxisMinimumSoffit = [&](std::size_t firstDirection, std::size_t secondDirection,
                                                            const std::vector<double>& currentSoffit) noexcept {
                    double lowestSoffit = currentSoffit[spanIndex];
                    if (touchesBelow && !summaries[spanIndex - 1U].isDirectlyGrounded) {
                        lowestSoffit = std::min(lowestSoffit, currentSoffit[spanIndex - 1U]);
                    }
                    for (const std::size_t directionIndex : {firstDirection, secondDirection}) {
                        forEachOverlappingNeighborSpan(
                            columnIndex, span, volume, cardinalNeighborOffsets[directionIndex].first,
                            cardinalNeighborOffsets[directionIndex].second,
                            [&](std::size_t neighborSpanIndex, double /*overlapHeightMeters*/) {
                                if (!summaries[neighborSpanIndex].isDirectlyGrounded) {
                                    lowestSoffit = std::min(lowestSoffit, currentSoffit[neighborSpanIndex]);
                                }
                            });
                    }
                    return lowestSoffit;
                };
                nextSoffitEast[spanIndex] = propagateAxisMinimumSoffit(0U, 1U, minimumConnectedSoffitEastOut);
                nextSoffitNorth[spanIndex] = propagateAxisMinimumSoffit(2U, 3U, minimumConnectedSoffitNorthOut);
            });
        bool anyChanged = false;
        for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
            if (nextSoffitEast[spanIndex] != minimumConnectedSoffitEastOut[spanIndex] ||
                nextSoffitNorth[spanIndex] != minimumConnectedSoffitNorthOut[spanIndex]) {
                anyChanged = true;
            }
            for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
                if (nextTips[directionIndex][spanIndex] != cantileverTipDistances[directionIndex][spanIndex]) {
                    anyChanged = true;
                }
            }
        }
        for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
            cantileverTipDistances[directionIndex].swap(nextTips[directionIndex]);
        }
        minimumConnectedSoffitEastOut.swap(nextSoffitEast);
        minimumConnectedSoffitNorthOut.swap(nextSoffitNorth);
        if (!anyChanged) {
            break;
        }
    }

    cantileverMaximumTipDistanceOut.assign(spanCount, 0.0);
    for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
        double shortestCantileverLength = infinityMeters;
        for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
            const std::size_t outwardDirection = oppositeDirectionIndices[directionIndex];
            if (std::isfinite(directionalDistances[directionIndex][spanIndex]) &&
                !std::isfinite(directionalDistances[outwardDirection][spanIndex])) {
                shortestCantileverLength =
                    std::min(shortestCantileverLength, cantileverTipDistances[directionIndex][spanIndex]);
            }
        }
        cantileverMaximumTipDistanceOut[spanIndex] =
            std::isfinite(shortestCantileverLength) ? shortestCantileverLength : 0.0;
    }
}

} // namespace derivean::engine::stratifiedContinuum::detail
