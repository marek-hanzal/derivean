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
        for (std::size_t spanIndex = volume.columnSpanOffsets[columnIndex];
             spanIndex < volume.columnSpanOffsets[columnIndex + 1U]; ++spanIndex) {
            if (!summaries[spanIndex].isDirectlyGrounded) {
                callback(columnIndex, spanIndex, volume.spans[spanIndex]);
            }
        }
    });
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

    const std::uint32_t maximumGridSpan = std::max(volume.columnCountEast, volume.columnCountNorth);
    const std::uint32_t iterationCount = std::min(maximumGridSpan, defaultSupportDistanceIterationCount);
    std::array<std::vector<double>, 4U> nextDistances = directionalDistances;

    for (std::uint32_t iterationIndex = 0U; iterationIndex < iterationCount; ++iterationIndex) {
        runUnsupportedSpanPass(volume, summaries, workQueue,
                               [&](std::size_t columnIndex, std::size_t spanIndex, const StratifiedColumnSpan& span) {
                                   for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
                                       double shortestDistance = directionalDistances[directionIndex][spanIndex];
                                       forEachOverlappingNeighborSpan(
                                           columnIndex, span, volume, cardinalNeighborOffsets[directionIndex].first,
                                           cardinalNeighborOffsets[directionIndex].second,
                                           [&](std::size_t neighborSpanIndex, double /*overlapHeightMeters*/) {
                                               shortestDistance =
                                                   std::min(shortestDistance,
                                                            directionalDistances[directionIndex][neighborSpanIndex] +
                                                                spacingMeters);
                                           });
                                       nextDistances[directionIndex][spanIndex] = shortestDistance;
                                   }
                               });
        for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
            directionalDistances[directionIndex].swap(nextDistances[directionIndex]);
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

    for (std::uint32_t iterationIndex = 0U; iterationIndex < iterationCount; ++iterationIndex) {
        runUnsupportedSpanPass(
            volume, summaries, workQueue,
            [&](std::size_t columnIndex, std::size_t spanIndex, const StratifiedColumnSpan& span) {
                for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
                    double maximumTipDistance = cantileverTipDistances[directionIndex][spanIndex];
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
        for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
            cantileverTipDistances[directionIndex].swap(nextTips[directionIndex]);
        }
        minimumConnectedSoffitEastOut.swap(nextSoffitEast);
        minimumConnectedSoffitNorthOut.swap(nextSoffitNorth);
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

std::vector<double> propagateArchingLoadToGroundedPillars(const StratifiedMatterVolume& volume,
                                                          const std::vector<StratifiedSpanStressSummary>& summaries,
                                                          double gravityMetersPerSecondSquared,
                                                          core::WorkQueue* workQueue) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const std::size_t spanCount = volume.spans.size();
    std::vector<double> pillarTransferredLoadPascals(spanCount, 0.0);
    std::vector<double> minimumDistanceToSupport(spanCount, 0.0);
    std::vector<double> activeFlowLoadPascals(spanCount, 0.0);

    for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
        minimumDistanceToSupport[spanIndex] = std::min({summaries[spanIndex].distanceToGroundedEastNegativeMeters,
                                                        summaries[spanIndex].distanceToGroundedEastPositiveMeters,
                                                        summaries[spanIndex].distanceToGroundedNorthNegativeMeters,
                                                        summaries[spanIndex].distanceToGroundedNorthPositiveMeters});
        if (!summaries[spanIndex].isDirectlyGrounded) {
            activeFlowLoadPascals[spanIndex] =
                computeSpanTotalArealMassKilogramsPerSquareMeter(volume.spans[spanIndex]) *
                gravityMetersPerSecondSquared;
        }
    }

    std::vector<double> nextFlowLoadPascals(spanCount, 0.0);
    for (std::uint32_t sweepIndex = 0U; sweepIndex < defaultStressArchingIterationCount; ++sweepIndex) {
        nextFlowLoadPascals.assign(spanCount, 0.0);
        runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
            for (std::size_t spanIndex = volume.columnSpanOffsets[columnIndex];
                 spanIndex < volume.columnSpanOffsets[columnIndex + 1U]; ++spanIndex) {
                const StratifiedColumnSpan& span = volume.spans[spanIndex];
                const double currentDistance = minimumDistanceToSupport[spanIndex];
                double incomingLoadPascals = 0.0;
                forEachValidCardinalNeighborColumn(
                    columnIndex, volume,
                    [&](std::int64_t deltaEast, std::int64_t deltaNorth, std::size_t neighborColumnIndex) {
                        forEachOverlappingNeighborSpan(
                            columnIndex, span, volume, deltaEast, deltaNorth,
                            [&](std::size_t neighborSpanIndex, double /*overlapHeightMeters*/) {
                                if (summaries[neighborSpanIndex].isDirectlyGrounded ||
                                    activeFlowLoadPascals[neighborSpanIndex] <= 0.0) {
                                    return;
                                }
                                const double neighborDistance = minimumDistanceToSupport[neighborSpanIndex];
                                if (!(currentDistance < neighborDistance - 1.0e-6)) {
                                    return;
                                }
                                std::uint32_t downhillTargetCount = 0U;
                                for (const auto& [reverseEast, reverseNorth] : cardinalNeighborOffsets) {
                                    forEachOverlappingNeighborSpan(
                                        neighborColumnIndex, volume.spans[neighborSpanIndex], volume, reverseEast,
                                        reverseNorth, [&](std::size_t targetSpanIndex, double /*targetOverlap*/) {
                                            if (minimumDistanceToSupport[targetSpanIndex] < neighborDistance - 1.0e-6) {
                                                ++downhillTargetCount;
                                            }
                                        });
                                }
                                if (downhillTargetCount > 0U) {
                                    incomingLoadPascals += activeFlowLoadPascals[neighborSpanIndex] /
                                                           static_cast<double>(downhillTargetCount);
                                }
                            });
                    });
                if (summaries[spanIndex].isDirectlyGrounded) {
                    pillarTransferredLoadPascals[spanIndex] += incomingLoadPascals;
                } else {
                    nextFlowLoadPascals[spanIndex] = incomingLoadPascals;
                }
            }
        });
        activeFlowLoadPascals.swap(nextFlowLoadPascals);
    }

    return pillarTransferredLoadPascals;
}

} // namespace derivean::engine::stratifiedContinuum::detail
