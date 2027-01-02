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

void smoothBlock3x3ChunkGaussSeidelPre(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                       double* solutionData, core::WorkQueue* workQueue) {
    dispatchDeterministicAggregateChunks(
        level.aggregateCount, rigidPlateFirstLevelAssemblyThreshold, workQueue,
        [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
            for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
                relaxBlock3x3ChunkForwardGaussSeidelNode(level, beginNode, nodeIndex, rightHandSideData[base + 0U],
                                                         rightHandSideData[base + 1U], rightHandSideData[base + 2U],
                                                         solutionData);
            }
        });
}

void smoothBlock3x3ChunkGaussSeidelPost(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                        std::vector<double>& solutionInOut, std::vector<double>& scratchInOut,
                                        core::WorkQueue* workQueue) {
    const double* currentData = solutionInOut.data();
    double* updatedData = scratchInOut.data();
    dispatchDeterministicAggregateChunks(
        level.aggregateCount, rigidPlateFirstLevelAssemblyThreshold, workQueue,
        [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
            for (std::uint32_t nodeIndex = endNode; nodeIndex-- > beginNode;) {
                const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
                computeBlock3x3ChunkBackwardGaussSeidelNode(
                    level, beginNode, endNode, nodeIndex, rightHandSideData, currentData,
                    updatedData + static_cast<std::size_t>(beginNode) * 3U, updatedData[base + 0U],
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
                                       bool afterForwardZeroGaussSeidel, std::uint32_t forwardGaussSeidelChunkSize) {
    const auto restrictRange = [&](std::uint32_t beginParent, std::uint32_t endParent) noexcept {
        const std::uint32_t* upperTriangleOffsets = fineLevel.upperTriangleOffsets.data();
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
                    // Chunk-local forward Gauss-Seidel satisfies D_i x_i + sum_{chunkBegin <= j < i} A_ij x_j = b_i,
                    // so r_i = -(sum_{j < chunkBegin} A_ij x_j + sum_{j > i} A_ij x_j) with zero diagonal multiply.
                    const std::uint32_t upperBegin = upperTriangleOffsets[childNode];
                    const std::uint32_t rowEnd = fineLevel.rowOffsets[static_cast<std::size_t>(childNode) + 1U];
                    double residualDropX = 0.0;
                    double residualDropY = 0.0;
                    double residualDropZ = 0.0;
                    if (forwardGaussSeidelChunkSize > 0U && forwardGaussSeidelChunkSize < fineLevel.aggregateCount) {
                        const std::uint32_t chunkBegin =
                            (childNode / forwardGaussSeidelChunkSize) * forwardGaussSeidelChunkSize;
                        if (chunkBegin > 0U) {
                            const std::uint32_t rowBegin = fineLevel.rowOffsets[childNode];
                            std::uint32_t crossChunkEnd = rowBegin;
                            while (crossChunkEnd < upperBegin && neighborAggregates[crossChunkEnd] < chunkBegin) {
                                ++crossChunkEnd;
                            }
                            if (crossChunkEnd > rowBegin) {
                                accumulateOffDiagonalBlocks3x3(fineLevel, rowBegin, crossChunkEnd, currentSolution,
                                                               residualDropX, residualDropY, residualDropZ);
                            }
                        }
                    }
                    accumulateOffDiagonalBlocks3x3(fineLevel, upperBegin, rowEnd, currentSolution, residualDropX,
                                                   residualDropY, residualDropZ);
                    sumX -= residualDropX;
                    sumY -= residualDropY;
                    sumZ -= residualDropZ;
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
    if (workQueue != nullptr && fineLevel.aggregateCount >= rigidPlateFirstLevelAssemblyThreshold &&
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
