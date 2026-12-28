#include "stratified-continuum/fn/InternalSupportPropagationHelpers.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

namespace {

void cascadeVerticalStackLoadDown(std::size_t beginOffset, std::size_t endOffset, const StratifiedMatterVolume& volume,
                                  const std::vector<StratifiedSpanStressSummary>& summaries,
                                  const std::vector<std::uint32_t>& horizontalDownhillCount,
                                  std::vector<double>& loadPascals) noexcept {
    for (std::size_t reverseStep = 0U; reverseStep < (endOffset - beginOffset); ++reverseStep) {
        const std::size_t spanIndex = endOffset - 1U - reverseStep;
        const bool touchesBelow = spanIndex > beginOffset &&
                                  (volume.spans[spanIndex].bottomElevationMeters <=
                                   volume.spans[spanIndex - 1U].topElevationMeters + verticalContactToleranceMeters);
        if (!summaries[spanIndex].isDirectlyGrounded && horizontalDownhillCount[spanIndex] == 0U && touchesBelow) {
            loadPascals[spanIndex - 1U] += loadPascals[spanIndex];
            loadPascals[spanIndex] = 0.0;
        }
    }
}

} // namespace

void propagateArchingLoadToGroundedPillars(const StratifiedMatterVolume& volume,
                                           const std::vector<StratifiedSpanStressSummary>& summaries,
                                           double gravityMetersPerSecondSquared, core::WorkQueue* workQueue,
                                           StratifiedContinuumStepWorkspace& workspace) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const std::size_t spanCount = volume.spans.size();
    auto& pillarTransferredLoadPascals = workspace.pillarTransferredLoadPascals;
    auto& minimumDistanceToSupport = workspace.minimumDistanceToSupport;
    auto& activeFlowLoadPascals = workspace.activeFlowLoadPascals;
    auto& horizontalDownhillCount = workspace.horizontalDownhillCount;
    auto& nextFlowLoadPascals = workspace.nextFlowLoadPascals;

    pillarTransferredLoadPascals.assign(spanCount, 0.0);
    minimumDistanceToSupport.assign(spanCount, 0.0);
    activeFlowLoadPascals.assign(spanCount, 0.0);
    horizontalDownhillCount.assign(spanCount, 0U);
    double totalInitialUnsupportedLoad = 0.0;

    for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
        minimumDistanceToSupport[spanIndex] = std::min({summaries[spanIndex].distanceToGroundedEastNegativeMeters,
                                                        summaries[spanIndex].distanceToGroundedEastPositiveMeters,
                                                        summaries[spanIndex].distanceToGroundedNorthNegativeMeters,
                                                        summaries[spanIndex].distanceToGroundedNorthPositiveMeters});
        if (!summaries[spanIndex].isDirectlyGrounded) {
            activeFlowLoadPascals[spanIndex] =
                computeSpanTotalArealMassKilogramsPerSquareMeter(volume.spans[spanIndex]) *
                gravityMetersPerSecondSquared;
            totalInitialUnsupportedLoad += activeFlowLoadPascals[spanIndex];
        }
    }

    runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
            if (summaries[spanIndex].isDirectlyGrounded) {
                continue;
            }
            const double spanDistance = minimumDistanceToSupport[spanIndex];
            std::uint32_t downhillCount = 0U;
            for (const auto& [deltaEast, deltaNorth] : cardinalNeighborOffsets) {
                forEachOverlappingNeighborSpan(columnIndex, volume.spans[spanIndex], volume, deltaEast, deltaNorth,
                                               [&](std::size_t targetSpanIndex, double /*targetOverlap*/) {
                                                   if (minimumDistanceToSupport[targetSpanIndex] <
                                                       spanDistance - 1.0e-6) {
                                                       ++downhillCount;
                                                   }
                                               });
            }
            horizontalDownhillCount[spanIndex] = downhillCount;
        }
        cascadeVerticalStackLoadDown(beginOffset, endOffset, volume, summaries, horizontalDownhillCount,
                                     activeFlowLoadPascals);
    });

    const std::uint32_t maximumSweeps = (volume.columnCountEast + volume.columnCountNorth) * 2U;
    nextFlowLoadPascals.resize(spanCount);
    for (std::uint32_t sweepIndex = 0U; sweepIndex < maximumSweeps; ++sweepIndex) {
        double maximumRemainingLoad = 0.0;
        for (const double load : activeFlowLoadPascals) {
            maximumRemainingLoad = std::max(maximumRemainingLoad, load);
        }
        if (maximumRemainingLoad <= 1.0e-12 * std::max(totalInitialUnsupportedLoad, 1.0)) {
            break;
        }
        nextFlowLoadPascals.assign(spanCount, 0.0);
        runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
            const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
            const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
            for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
                const StratifiedColumnSpan& span = volume.spans[spanIndex];
                const double currentDistance = minimumDistanceToSupport[spanIndex];
                double incomingLoadPascals = 0.0;
                forEachValidCardinalNeighborColumn(
                    columnIndex, volume,
                    [&](std::int64_t deltaEast, std::int64_t deltaNorth, std::size_t /*neighborColumnIndex*/) {
                        forEachOverlappingNeighborSpan(
                            columnIndex, span, volume, deltaEast, deltaNorth,
                            [&](std::size_t neighborSpanIndex, double /*overlapHeightMeters*/) {
                                if (summaries[neighborSpanIndex].isDirectlyGrounded ||
                                    activeFlowLoadPascals[neighborSpanIndex] <= 0.0 ||
                                    horizontalDownhillCount[neighborSpanIndex] == 0U) {
                                    return;
                                }
                                if (currentDistance < minimumDistanceToSupport[neighborSpanIndex] - 1.0e-6) {
                                    incomingLoadPascals +=
                                        activeFlowLoadPascals[neighborSpanIndex] /
                                        static_cast<double>(horizontalDownhillCount[neighborSpanIndex]);
                                }
                            });
                    });
                if (summaries[spanIndex].isDirectlyGrounded) {
                    pillarTransferredLoadPascals[spanIndex] += incomingLoadPascals;
                } else {
                    nextFlowLoadPascals[spanIndex] = incomingLoadPascals;
                }
            }
            cascadeVerticalStackLoadDown(beginOffset, endOffset, volume, summaries, horizontalDownhillCount,
                                         nextFlowLoadPascals);
        });
        activeFlowLoadPascals.swap(nextFlowLoadPascals);
    }
}

} // namespace derivean::engine::stratifiedContinuum::detail
