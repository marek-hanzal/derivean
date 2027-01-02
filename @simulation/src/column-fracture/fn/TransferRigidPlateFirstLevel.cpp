#include "column-fracture/fn/RigidPlateMultigridSmoothers.hpp"

#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {

void restrictFineResidualToFirstLevel(const MembraneSolverWorkspace& membraneWorkspace,
                                      const RigidPlateMultigridHierarchy& hierarchy,
                                      const TangentVector2D* residualData, const TangentVector2D* smoothedData,
                                      double* firstLevelRightHandSideOut, double* fusedFirstLevelGaussSeidelSolutionOut,
                                      core::WorkQueue* workQueue) {
    const auto* coarseFrames = membraneWorkspace.geometry->coarseTangentFrames.data();
    const auto& firstLevel = hierarchy.coarseLevels.front();
    const std::uint32_t firstLevelCount = firstLevel.aggregateCount;
    // Use identical deterministic aggregate chunk boundaries on 1T and NT so fused chunk-local forward Block-3x3
    // Gauss-Seidel preserves exact bitwise parity with zero extra WorkQueue barriers.
    dispatchDeterministicAggregateChunks(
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
                if (fusedFirstLevelGaussSeidelSolutionOut != nullptr) {
                    relaxBlock3x3ChunkForwardGaussSeidelNode(firstLevel, beginAggregate, aggregateIndex, torqueX,
                                                             torqueY, torqueZ, fusedFirstLevelGaussSeidelSolutionOut);
                }
            }
        });
}

void smoothFirstLevelPostAndProlongateToFine(const MembraneSolverWorkspace& membraneWorkspace,
                                             const RigidPlateMultigridHierarchy& hierarchy,
                                             const double* rightHandSideData, bool useChunkParallelGaussSeidel,
                                             double* firstLevelSolutionInOut, TangentVector2D* fineSmoothedInOut,
                                             core::WorkQueue* workQueue) {
    const auto& level = hierarchy.coarseLevels.front();
    const auto* coarseFrames = membraneWorkspace.geometry->coarseTangentFrames.data();
    if (useChunkParallelGaussSeidel) {
        const double* currentData = firstLevelSolutionInOut;
        // Fuses exact adjoint chunk-local backward Block-3x3 Gauss-Seidel with L0->fine Euler prolongation across all
        // cores in one race-free pass using a 6 KB stack tile per chunk (zero DRAM writeback, exact 1T == NT parity).
        dispatchDeterministicAggregateChunks(
            level.aggregateCount, rigidPlateFirstLevelAssemblyThreshold, workQueue,
            [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
                assert(endNode - beginNode <= rigidPlateParallelAggregateChunkSize);
                std::array<double, static_cast<std::size_t>(rigidPlateParallelAggregateChunkSize) * 3U>
                    chunkUpdatedSolution{};
                for (std::uint32_t nodeIndex = endNode; nodeIndex-- > beginNode;) {
                    double updatedX = 0.0;
                    double updatedY = 0.0;
                    double updatedZ = 0.0;
                    computeBlock3x3ChunkBackwardGaussSeidelNode(level, beginNode, endNode, nodeIndex, rightHandSideData,
                                                                currentData, chunkUpdatedSolution.data(), updatedX,
                                                                updatedY, updatedZ);
                    const std::size_t localBase = static_cast<std::size_t>(nodeIndex - beginNode) * 3U;
                    chunkUpdatedSolution[localBase + 0U] = updatedX;
                    chunkUpdatedSolution[localBase + 1U] = updatedY;
                    chunkUpdatedSolution[localBase + 2U] = updatedZ;
                    prolongateAggregateEulerToFineCells(hierarchy, coarseFrames, nodeIndex, updatedX, updatedY,
                                                        updatedZ, fineSmoothedInOut);
                }
            });
        return;
    }

    for (std::uint32_t nodeIndex = level.aggregateCount; nodeIndex-- > 0U;) {
        relaxBlock3x3GaussSeidelNode(level, nodeIndex, rightHandSideData, false, firstLevelSolutionInOut);
        const std::size_t base = static_cast<std::size_t>(nodeIndex) * 3U;
        prolongateAggregateEulerToFineCells(hierarchy, coarseFrames, nodeIndex, firstLevelSolutionInOut[base + 0U],
                                            firstLevelSolutionInOut[base + 1U], firstLevelSolutionInOut[base + 2U],
                                            fineSmoothedInOut);
    }
}

} // namespace derivean::simulation::columnFracture::detail
