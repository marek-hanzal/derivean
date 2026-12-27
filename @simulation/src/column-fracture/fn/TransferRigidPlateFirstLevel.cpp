#include "column-fracture/fn/RigidPlateMultigridSmoothers.hpp"

#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {

void restrictFineResidualToFirstLevel(const MembraneSolverWorkspace& membraneWorkspace,
                                      const RigidPlateMultigridHierarchy& hierarchy,
                                      const TangentVector2D* residualData, const TangentVector2D* smoothedData,
                                      double* firstLevelRightHandSideOut, double* fusedFirstLevelJacobiSolutionOut,
                                      double firstLevelJacobiDampingFactor, core::WorkQueue* workQueue) {
    const auto* coarseFrames = membraneWorkspace.geometry->coarseTangentFrames.data();
    const auto& firstLevel = hierarchy.coarseLevels.front();
    const std::uint32_t firstLevelCount = firstLevel.aggregateCount;
    const auto* firstLevelInverseDiagonals =
        fusedFirstLevelJacobiSolutionOut != nullptr ? firstLevel.inverseDiagonalBlocks.data() : nullptr;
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
                if (fusedFirstLevelJacobiSolutionOut != nullptr) {
                    applyDampedInverseBlock3x3(
                        firstLevelInverseDiagonals[aggregateIndex], firstLevelJacobiDampingFactor, torqueX, torqueY,
                        torqueZ, fusedFirstLevelJacobiSolutionOut[base + 0U],
                        fusedFirstLevelJacobiSolutionOut[base + 1U], fusedFirstLevelJacobiSolutionOut[base + 2U]);
                }
            }
        });
}

void smoothFirstLevelPostAndProlongateToFine(const MembraneSolverWorkspace& membraneWorkspace,
                                             const RigidPlateMultigridHierarchy& hierarchy,
                                             const double* rightHandSideData, double dampingFactor,
                                             bool useParallelBlockJacobi, double* firstLevelSolutionInOut,
                                             TangentVector2D* fineSmoothedInOut, core::WorkQueue* workQueue) {
    const auto& level = hierarchy.coarseLevels.front();
    const auto* coarseFrames = membraneWorkspace.geometry->coarseTangentFrames.data();
    if (useParallelBlockJacobi) {
        const double* currentData = firstLevelSolutionInOut;
        // Fuses L0 post-smooth with L0->fine Euler prolongation into one barrierless pass over disjoint child cells.
        dispatchAggregateChunks(
            level.aggregateCount, rigidPlateFirstLevelAssemblyThreshold, workQueue,
            [&](std::uint32_t beginNode, std::uint32_t endNode) noexcept {
                for (std::uint32_t nodeIndex = beginNode; nodeIndex < endNode; ++nodeIndex) {
                    double updatedX = 0.0;
                    double updatedY = 0.0;
                    double updatedZ = 0.0;
                    computeBlock3x3JacobiPostUpdate(level, nodeIndex, rightHandSideData, dampingFactor, currentData,
                                                    updatedX, updatedY, updatedZ);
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
