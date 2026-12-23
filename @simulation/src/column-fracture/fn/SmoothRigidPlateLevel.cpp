#include "column-fracture/fn/RigidPlateMultigridSmoothers.hpp"

#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {

void applyBlock3x3MatrixVector(const RigidPlateMultigridLevel& level, const double* inputData, double* outputData,
                               core::WorkQueue* workQueue) {
    dispatchAggregateChunks(level.aggregateCount, rigidPlateParallelAggregateThreshold, workQueue,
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
    dispatchAggregateChunks(
        level.aggregateCount, rigidPlateParallelAggregateThreshold, workQueue,
        [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
            for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
                const double rightX = rightHandSideData[base + 0U];
                const double rightY = rightHandSideData[base + 1U];
                const double rightZ = rightHandSideData[base + 2U];
                const auto& inverse = level.inverseDiagonalBlocks[nodeIndex];
                solutionData[base + 0U] =
                    dampingFactor * (inverse[0] * rightX + inverse[1] * rightY + inverse[2] * rightZ);
                solutionData[base + 1U] =
                    dampingFactor * (inverse[3] * rightX + inverse[4] * rightY + inverse[5] * rightZ);
                solutionData[base + 2U] =
                    dampingFactor * (inverse[6] * rightX + inverse[7] * rightY + inverse[8] * rightZ);
            }
        });
}

void smoothBlock3x3JacobiPost(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                              double dampingFactor, std::vector<double>& solutionInOut,
                              std::vector<double>& scratchInOut, core::WorkQueue* workQueue) {
    const double* currentData = solutionInOut.data();
    double* updatedData = scratchInOut.data();
    dispatchAggregateChunks(
        level.aggregateCount, rigidPlateParallelAggregateThreshold, workQueue,
        [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
            for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
                double productX = 0.0;
                double productY = 0.0;
                double productZ = 0.0;
                computeBlock3x3RowProduct(level, nodeIndex, currentData, productX, productY, productZ);
                const double residualX = rightHandSideData[base + 0U] - productX;
                const double residualY = rightHandSideData[base + 1U] - productY;
                const double residualZ = rightHandSideData[base + 2U] - productZ;
                const auto& inverse = level.inverseDiagonalBlocks[nodeIndex];
                updatedData[base + 0U] =
                    currentData[base + 0U] +
                    dampingFactor * (inverse[0] * residualX + inverse[1] * residualY + inverse[2] * residualZ);
                updatedData[base + 1U] =
                    currentData[base + 1U] +
                    dampingFactor * (inverse[3] * residualX + inverse[4] * residualY + inverse[5] * residualZ);
                updatedData[base + 2U] =
                    currentData[base + 2U] +
                    dampingFactor * (inverse[6] * residualX + inverse[7] * residualY + inverse[8] * residualZ);
            }
        });
    solutionInOut.swap(scratchInOut);
}

void smoothBlock3x3SerialGaussSeidel(const RigidPlateMultigridLevel& level, const double* rightHandSideData,
                                     double* solutionData, bool reverse, bool zeroInitialGuess) noexcept {
    if (zeroInitialGuess) {
        std::fill(solutionData, solutionData + static_cast<std::size_t>(level.aggregateCount) * 3U, 0.0);
    }
    const auto relaxNode = [&](std::uint32_t nodeIndex) noexcept {
        const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
        double residualX = rightHandSideData[base + 0U];
        double residualY = rightHandSideData[base + 1U];
        double residualZ = rightHandSideData[base + 2U];
        const std::uint32_t rowBegin = level.rowOffsets[nodeIndex];
        const std::uint32_t rowEnd = level.rowOffsets[static_cast<std::size_t>(nodeIndex) + 1U];
        for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
            const std::size_t neighborBase = static_cast<std::size_t>(level.neighborAggregates[slot]) * 3U;
            const auto& offDiagonal = level.offDiagonalBlocks[slot];
            const double neighborX = solutionData[neighborBase + 0U];
            const double neighborY = solutionData[neighborBase + 1U];
            const double neighborZ = solutionData[neighborBase + 2U];
            residualX -= offDiagonal[0] * neighborX + offDiagonal[1] * neighborY + offDiagonal[2] * neighborZ;
            residualY -= offDiagonal[3] * neighborX + offDiagonal[4] * neighborY + offDiagonal[5] * neighborZ;
            residualZ -= offDiagonal[6] * neighborX + offDiagonal[7] * neighborY + offDiagonal[8] * neighborZ;
        }
        const auto& inverse = level.inverseDiagonalBlocks[nodeIndex];
        solutionData[base + 0U] = inverse[0] * residualX + inverse[1] * residualY + inverse[2] * residualZ;
        solutionData[base + 1U] = inverse[3] * residualX + inverse[4] * residualY + inverse[5] * residualZ;
        solutionData[base + 2U] = inverse[6] * residualX + inverse[7] * residualY + inverse[8] * residualZ;
    };
    if (reverse) {
        for (std::uint32_t nodeIndex = level.aggregateCount; nodeIndex-- > 0U;) {
            relaxNode(nodeIndex);
        }
    } else {
        for (std::uint32_t nodeIndex = 0U; nodeIndex < level.aggregateCount; ++nodeIndex) {
            relaxNode(nodeIndex);
        }
    }
}

void restrictCoarseResidualToNextLevel(const RigidPlateMultigridLevel& fineLevel, std::uint32_t nextAggregateCount,
                                       const double* rightHandSideData, const double* currentSolution,
                                       double* nextRightHandSideOut, core::WorkQueue* workQueue) {
    dispatchAggregateChunks(nextAggregateCount, rigidPlateFirstLevelAssemblyThreshold, workQueue,
                            [&](std::uint32_t beginParent, std::uint32_t endParent) noexcept {
                                for (std::uint32_t parentIndex = beginParent; parentIndex < endParent; ++parentIndex) {
                                    double sumX = 0.0;
                                    double sumY = 0.0;
                                    double sumZ = 0.0;
                                    const std::uint32_t childBegin = fineLevel.childOffsetsByParent[parentIndex];
                                    const std::uint32_t childEnd =
                                        fineLevel.childOffsetsByParent[static_cast<std::size_t>(parentIndex) + 1U];
                                    for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                                        const std::uint32_t childNode = fineLevel.childIndicesByParent[childSlot];
                                        double productX = 0.0;
                                        double productY = 0.0;
                                        double productZ = 0.0;
                                        computeBlock3x3RowProduct(fineLevel, childNode, currentSolution, productX,
                                                                  productY, productZ);
                                        const std::size_t childBase = static_cast<std::size_t>(childNode) * 3U;
                                        sumX += rightHandSideData[childBase + 0U] - productX;
                                        sumY += rightHandSideData[childBase + 1U] - productY;
                                        sumZ += rightHandSideData[childBase + 2U] - productZ;
                                    }
                                    const std::size_t parentBase = static_cast<std::size_t>(parentIndex) * 3U;
                                    nextRightHandSideOut[parentBase + 0U] = sumX;
                                    nextRightHandSideOut[parentBase + 1U] = sumY;
                                    nextRightHandSideOut[parentBase + 2U] = sumZ;
                                }
                            });
}

void prolongateCoarseCorrectionToFineLevel(const RigidPlateMultigridLevel& fineLevel, const double* coarseCorrection,
                                           double* fineSolutionInOut, core::WorkQueue* workQueue) {
    dispatchAggregateChunks(fineLevel.aggregateCount, rigidPlateParallelAggregateThreshold, workQueue,
                            [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
                                for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                                    const std::size_t parentBase =
                                        static_cast<std::size_t>(fineLevel.parentAggregateByChild[nodeIndex]) * 3U;
                                    const std::size_t nodeBase = static_cast<std::size_t>(nodeIndex) * 3U;
                                    fineSolutionInOut[nodeBase + 0U] += coarseCorrection[parentBase + 0U];
                                    fineSolutionInOut[nodeBase + 1U] += coarseCorrection[parentBase + 1U];
                                    fineSolutionInOut[nodeBase + 2U] += coarseCorrection[parentBase + 2U];
                                }
                            });
}

void restrictFineResidualToFirstLevel(const MembraneSolverWorkspace& membraneWorkspace,
                                      const RigidPlateMultigridHierarchy& hierarchy,
                                      const TangentVector2D* residualData, const TangentVector2D* smoothedData,
                                      double* firstLevelRightHandSideOut, core::WorkQueue* workQueue) {
    const auto* coarseFrames = membraneWorkspace.geometry->coarseTangentFrames.data();
    const std::uint32_t firstLevelCount = hierarchy.coarseLevels.front().aggregateCount;
    dispatchAggregateChunks(
        firstLevelCount, rigidPlateFirstLevelAssemblyThreshold, workQueue,
        [&](std::uint32_t beginAggregate, std::uint32_t endAggregate) noexcept {
            for (std::uint32_t aggregateIndex = beginAggregate; aggregateIndex < endAggregate; ++aggregateIndex) {
                double torqueX = 0.0;
                double torqueY = 0.0;
                double torqueZ = 0.0;
                const std::uint32_t childBegin = hierarchy.firstLevelChildOffsets[aggregateIndex];
                const std::uint32_t childEnd =
                    hierarchy.firstLevelChildOffsets[static_cast<std::size_t>(aggregateIndex) + 1U];
                for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                    const std::uint32_t cellIndex = hierarchy.firstLevelChildCells[childSlot];
                    double actionEast = 0.0;
                    double actionNorth = 0.0;
                    computeFineTangentAction(membraneWorkspace, smoothedData, cellIndex, actionEast, actionNorth);
                    const double residualEast = residualData[cellIndex].east - actionEast;
                    const double residualNorth = residualData[cellIndex].north - actionNorth;
                    const auto& frame = coarseFrames[cellIndex];
                    torqueX += residualEast * static_cast<double>(frame.northX) -
                               residualNorth * static_cast<double>(frame.eastX);
                    torqueY += residualEast * static_cast<double>(frame.northY) -
                               residualNorth * static_cast<double>(frame.eastY);
                    torqueZ += residualEast * static_cast<double>(frame.northZ) -
                               residualNorth * static_cast<double>(frame.eastZ);
                }
                const std::size_t base = static_cast<std::size_t>(aggregateIndex) * 3U;
                firstLevelRightHandSideOut[base + 0U] = torqueX;
                firstLevelRightHandSideOut[base + 1U] = torqueY;
                firstLevelRightHandSideOut[base + 2U] = torqueZ;
            }
        });
}

} // namespace derivean::simulation::columnFracture::detail
