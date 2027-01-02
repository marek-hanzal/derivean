#include "column-fracture/fn/RigidPlateMultigridSmoothers.hpp"

#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"

#include <hwy/highway.h>

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {

void applyBlock3x3MatrixVector(const RigidPlateMultigridLevel& level, const double* inputData, double* outputData,
                               core::WorkQueue* workQueue) {
    dispatchAggregateChunks(level.aggregateCount, rigidPlateParallelDispatchAggregateThreshold, workQueue,
                            [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
                                for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                                    const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
                                    computeBlock3x3RowProduct(level, nodeIndex, inputData, outputData[base + 0U],
                                                              outputData[base + 1U], outputData[base + 2U]);
                                }
                            });
}

void smoothBlock3x3JacobiPre(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                             double* solutionData, double dampingFactor, core::WorkQueue* workQueue) {
    dispatchAggregateChunks(level.aggregateCount, rigidPlateParallelDispatchAggregateThreshold, workQueue,
                            [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
                                for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                                    const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
                                    applyDampedInverseBlock3x3(level.inverseDiagonalBlocks[nodeIndex], dampingFactor,
                                                               rightHandSideData[base + 0U],
                                                               rightHandSideData[base + 1U],
                                                               rightHandSideData[base + 2U], solutionData[base + 0U],
                                                               solutionData[base + 1U], solutionData[base + 2U]);
                                }
                            });
}

void smoothBlock3x3JacobiPost(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                              double dampingFactor, std::vector<double>& solutionInOut,
                              std::vector<double>& scratchInOut, core::WorkQueue* workQueue) {
    const double* currentData = solutionInOut.data();
    double* updatedData = scratchInOut.data();
    dispatchAggregateChunks(level.aggregateCount, rigidPlateParallelDispatchAggregateThreshold, workQueue,
                            [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
                                for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                                    const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
                                    computeBlock3x3JacobiPostUpdate(level, nodeIndex, rightHandSideData, dampingFactor,
                                                                    currentData, updatedData[base + 0U],
                                                                    updatedData[base + 1U], updatedData[base + 2U]);
                                }
                            });
    solutionInOut.swap(scratchInOut);
}

void smoothBlock3x3SerialGaussSeidel(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                     double* solutionData, bool reverse, bool zeroInitialGuess) noexcept {
    if (zeroInitialGuess) {
        std::fill(solutionData, solutionData + static_cast<std::size_t>(level.aggregateCount) * 3U, 0.0);
    }
    if (reverse) {
        for (std::uint32_t nodeIndex = level.aggregateCount; nodeIndex-- > 0U;) {
            relaxBlock3x3GaussSeidelNode(level, nodeIndex, rightHandSideData, false, solutionData);
        }
    } else {
        for (std::uint32_t nodeIndex = 0U; nodeIndex < level.aggregateCount; ++nodeIndex) {
            relaxBlock3x3GaussSeidelNode(level, nodeIndex, rightHandSideData, zeroInitialGuess, solutionData);
        }
    }
}

void restrictCoarseResidualToNextLevel(const RigidPlateMultigridLevel& fineLevel, std::uint32_t nextAggregateCount,
                                       const double* rightHandSideData, const double* currentSolution,
                                       double* nextRightHandSideOut, core::WorkQueue* workQueue,
                                       bool afterForwardZeroGaussSeidel) {
    const auto restrictRange = [&](std::uint32_t beginParent, std::uint32_t endParent) noexcept {
        const std::uint32_t* neighborAggregates = fineLevel.neighborAggregates.data();
        for (std::uint32_t parentIndex = beginParent; parentIndex < endParent; ++parentIndex) {
            double sumX = 0.0;
            double sumY = 0.0;
            double sumZ = 0.0;
            const std::uint32_t childBegin = fineLevel.childOffsetsByParent[parentIndex];
            const std::uint32_t childEnd = fineLevel.childOffsetsByParent[static_cast<std::size_t>(parentIndex) + 1U];
            for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                const std::uint32_t childNode = fineLevel.childIndicesByParent[childSlot];
                if (afterForwardZeroGaussSeidel) {
                    // Forward Gauss-Seidel satisfies D_i x_i + sum_{j<i} A_ij x_j = b_i, so r_i = -sum_{j>i} A_ij x_j.
                    const std::uint32_t rowBegin = fineLevel.rowOffsets[childNode];
                    const std::uint32_t rowEnd = fineLevel.rowOffsets[static_cast<std::size_t>(childNode) + 1U];
                    std::uint32_t upperBegin = rowBegin;
                    while (upperBegin < rowEnd && neighborAggregates[upperBegin] <= childNode) {
                        ++upperBegin;
                    }
                    double upperX = 0.0;
                    double upperY = 0.0;
                    double upperZ = 0.0;
                    accumulateOffDiagonalBlocks3x3(fineLevel, upperBegin, rowEnd, currentSolution, upperX, upperY,
                                                   upperZ);
                    sumX -= upperX;
                    sumY -= upperY;
                    sumZ -= upperZ;
                } else {
                    double productX = 0.0;
                    double productY = 0.0;
                    double productZ = 0.0;
                    computeBlock3x3RowProduct(fineLevel, childNode, currentSolution, productX, productY, productZ);
                    const std::size_t childBase = static_cast<std::size_t>(childNode) * 3U;
                    sumX += rightHandSideData[childBase + 0U] - productX;
                    sumY += rightHandSideData[childBase + 1U] - productY;
                    sumZ += rightHandSideData[childBase + 2U] - productZ;
                }
            }
            const std::size_t parentBase = static_cast<std::size_t>(parentIndex) * 3U;
            nextRightHandSideOut[parentBase + 0U] = sumX;
            nextRightHandSideOut[parentBase + 1U] = sumY;
            nextRightHandSideOut[parentBase + 2U] = sumZ;
        }
    };
    if (workQueue != nullptr && fineLevel.aggregateCount >= rigidPlateParallelDispatchAggregateThreshold &&
        nextAggregateCount >= rigidPlateCoarseRestrictParallelParentThreshold) {
        const std::size_t chunkSize = rigidPlateCoarseRestrictParallelChunkSize;
        const std::size_t chunkCount = (static_cast<std::size_t>(nextAggregateCount) + chunkSize - 1U) / chunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginParent = static_cast<std::uint32_t>(chunkIndex * chunkSize);
            const std::uint32_t endParent = static_cast<std::uint32_t>(
                std::min<std::size_t>(static_cast<std::size_t>(beginParent) + chunkSize, nextAggregateCount));
            restrictRange(beginParent, endParent);
        });
    } else {
        restrictRange(0U, nextAggregateCount);
    }
}

void prolongateCoarseCorrectionToFineLevel(const RigidPlateMultigridLevel& fineLevel, const double* coarseCorrection,
                                           double* fineSolutionInOut, core::WorkQueue* workQueue) {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    dispatchAggregateChunks(fineLevel.aggregateCount, rigidPlateParallelProlongationThreshold, workQueue,
                            [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
                                for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                                    const std::size_t parentBase =
                                        static_cast<std::size_t>(fineLevel.parentAggregateByChild[nodeIndex]) * 3U;
                                    const std::size_t nodeBase = static_cast<std::size_t>(nodeIndex) * 3U;
                                    const auto sumPair =
                                        highway::Add(highway::LoadU(doublePairTag, fineSolutionInOut + nodeBase),
                                                     highway::LoadU(doublePairTag, coarseCorrection + parentBase));
                                    highway::StoreU(sumPair, doublePairTag, fineSolutionInOut + nodeBase);
                                    fineSolutionInOut[nodeBase + 2U] += coarseCorrection[parentBase + 2U];
                                }
                            });
}

} // namespace derivean::simulation::columnFracture::detail
