#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-tectonics/fn/NoNetRotationProjection.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

SlabRightHandSideUpdate assembleRightHandSideWithSlabPull(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                          std::span<const core::Vector3Double> activeSlabPullForces,
                                                          std::span<const double> activeSlabDragStiffness,
                                                          bool detectSignificantChange, double slabRelaxationWeight,
                                                          std::size_t adaptiveCellChunkSize, std::size_t cellChunkCount,
                                                          PlateVelocityWorkspace& workspace,
                                                          core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const double clampedRelaxation = std::clamp(slabRelaxationWeight, 0.0, 1.0);
    workspace.committedSlabPullForces.resize(cellCount);
    workspace.chunkSlabForceDifferenceSquared.resize(cellChunkCount);
    workspace.chunkSlabForceNormSquared.resize(cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint32_t localDragChangedCount = 0U;
            world::CompensatedSum localDifferenceSquared{};
            world::CompensatedSum localNormSquared{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidWeight = workspace.cellSolidFraction[cellIndex];
                core::Vector3Double targetSlabForce{};
                double targetSlabDrag = 0.0;
                if (solidWeight > 1.0e-4) {
                    if (cellIndex < activeSlabPullForces.size()) {
                        targetSlabForce = core::scaleVector(activeSlabPullForces[cellIndex], solidWeight);
                    }
                    if (cellIndex < activeSlabDragStiffness.size()) {
                        targetSlabDrag = solidWeight * activeSlabDragStiffness[cellIndex];
                    }
                }
                const core::Vector3Double previousSlabForce = workspace.committedSlabPullForces[cellIndex];
                const core::Vector3Double appliedSlabForce =
                    (detectSignificantChange && clampedRelaxation < 1.0)
                        ? core::addVectors(core::scaleVector(previousSlabForce, 1.0 - clampedRelaxation),
                                           core::scaleVector(targetSlabForce, clampedRelaxation))
                        : targetSlabForce;
                if (detectSignificantChange) {
                    const auto slabDifference = core::subtractVectors(targetSlabForce, previousSlabForce);
                    world::accumulate(localDifferenceSquared, core::computeDotProduct(slabDifference, slabDifference));
                    world::accumulate(localNormSquared,
                                      std::max(core::computeDotProduct(targetSlabForce, targetSlabForce),
                                               core::computeDotProduct(previousSlabForce, previousSlabForce)));
                }
                workspace.committedSlabPullForces[cellIndex] = appliedSlabForce;

                const double previousTotalDrag = workspace.cellTotalDragStiffness[cellIndex];
                const double targetTotalDrag = workspace.cellDragStiffness[cellIndex] + targetSlabDrag;
                const double nextTotalDrag =
                    (detectSignificantChange && clampedRelaxation < 1.0)
                        ? ((1.0 - clampedRelaxation) * previousTotalDrag + clampedRelaxation * targetTotalDrag)
                        : targetTotalDrag;
                if (detectSignificantChange) {
                    if (nextTotalDrag > 2.0 * previousTotalDrag || previousTotalDrag > 2.0 * nextTotalDrag) {
                        ++localDragChangedCount;
                    }
                }
                workspace.cellTotalDragStiffness[cellIndex] = nextTotalDrag;
                const core::Vector3Double force =
                    core::addVectors(workspace.baseRightHandSideNoSlab[cellIndex], appliedSlabForce);
                const auto& normal = grid.cellDirections[cellIndex];
                workspace.membraneWorkspace.rightHandSideNewtons[cellIndex] =
                    core::subtractVectors(force, core::scaleVector(normal, core::computeDotProduct(force, normal)));
            }
            if (detectSignificantChange) {
                workspace.chunkDragChangedCellCount[chunkIndex] = localDragChangedCount;
                workspace.chunkSlabForceDifferenceSquared[chunkIndex] = world::combined(localDifferenceSquared);
                workspace.chunkSlabForceNormSquared[chunkIndex] = world::combined(localNormSquared);
            }
        });
    // Balance net global driving torque before PCG in the exact drag-weighted zero-net-torque frame matching
    // FinalizePlateVelocityOutput.cpp so solved velocities satisfy (K + C) v = f' with zero frame mismatch.
    removeNetRigidRotationOnSphere(grid, workspace.cellTotalDragStiffness,
                                   workspace.membraneWorkspace.rightHandSideNewtons, true, workQueue);
    if (!detectSignificantChange) {
        return {};
    }
    std::size_t totalDragChangedCells = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        totalDragChangedCells += workspace.chunkDragChangedCellCount[chunkIndex];
    }
    const double totalDifferenceSquared =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(workspace.chunkSlabForceDifferenceSquared));
    const double totalNormSquared =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(workspace.chunkSlabForceNormSquared));
    const double relativeSlabForceChange =
        (totalNormSquared > 1.0e-30) ? std::sqrt(totalDifferenceSquared / totalNormSquared) : 0.0;
    return SlabRightHandSideUpdate{
        .significantDragChange = (totalDragChangedCells * 400U > static_cast<std::size_t>(cellCount)),
        .relativeSlabForceChange = relativeSlabForceChange,
    };
}

} // namespace derivean::simulation::columnTectonics::detail
