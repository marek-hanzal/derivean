#include "column-fracture/fn/MembraneSolverOperators.hpp"

#include "column-fracture/fn/RigidPlateCoarsePreconditioner.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {

// Fused L2-resident branchless 6-slot 2D-tangent SPD matvec + deterministic chunked dot product (p . A p).
double applyCompactTangentOperatorAndDot(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                         const MembraneSolverWorkspace& workspace,
                                         std::span<const TangentVector2D> input, std::span<TangentVector2D> output,
                                         std::vector<double>& chunkSums, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto* activeLinks = workspace.activeLinks.data();
    const auto* neighborIndices = workspace.geometry->neighborIndices.data();
    const auto* diagonalPointer = workspace.diagonalBlocks.data();
    const auto* inputPointer = input.data();
    auto* outputPointer = output.data();

    dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localDot{};
            for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto selfVector = inputPointer[cellIndex];
                const auto diagonal = diagonalPointer[cellIndex];
                double forceEast = diagonal.eastEast * selfVector.east + diagonal.eastNorth * selfVector.north;
                double forceNorth = diagonal.eastNorth * selfVector.east + diagonal.northNorth * selfVector.north;

                const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
                const std::uint32_t* cellNeighbors = neighborIndices + baseSlot;
                const ActiveTangentMembraneLink* cellLinks = activeLinks + baseSlot;

                for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                    const auto neighborVector = inputPointer[cellNeighbors[slot]];
                    const auto& link = cellLinks[slot];
                    const double neighborProjection = neighborVector.east * link.tangentNeighborEast +
                                                      neighborVector.north * link.tangentNeighborNorth;
                    forceEast += link.scaledTangentSelfEast * neighborProjection;
                    forceNorth += link.scaledTangentSelfNorth * neighborProjection;
                }

                outputPointer[cellIndex] = TangentVector2D{.east = forceEast, .north = forceNorth};
                world::accumulate(localDot, selfVector.east * forceEast + selfVector.north * forceNorth);
            }
            chunkSums[chunkIndex] = world::combined(localDot);
        });
    return sumChunkReductions(chunkSums);
}

void applyInitialCoarseRigidPlateCorrection(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                            std::size_t solverChunkSize, std::size_t chunkCount,
                                            MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t coarseDimension = static_cast<std::size_t>(workspace.coarseSpace.plateCount) * 3U;
    const auto* residualPointer = workspace.residual.data();
    const auto* actionPointer = workspace.action.data();
    const auto* coarseFramePointer = workspace.geometry->coarseTangentFrames.data();
    const std::int32_t* platePointer = workspace.coarseSpace.cellPlateIndices.data();
    double* chunkTorqueBufferPointer = workspace.coarseSpace.chunkPlateTorqueBuffer.data();

    (void)applyCompactTangentOperatorAndDot(grid, workspace, workspace.solution, workspace.action,
                                            workspace.chunkResidualSums, workQueue);
    dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            double* localTorque = chunkTorqueBufferPointer + chunkIndex * coarseDimension;
            std::fill(localTorque, localTorque + coarseDimension, 0.0);
            for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const std::int32_t plateIndex = platePointer[cellIndex];
                if (plateIndex < 0) {
                    continue;
                }
                const double residualEast = residualPointer[cellIndex].east - actionPointer[cellIndex].east;
                const double residualNorth = residualPointer[cellIndex].north - actionPointer[cellIndex].north;
                accumulateCoarsePlateTorque(plateIndex, coarseFramePointer[cellIndex], residualEast, residualNorth,
                                            localTorque);
            }
        });
    (void)finalizeCoarseRigidPlateCorrectionFromChunks(workspace.coarseSpace, chunkCount);
    addCoarseRigidPlateProlongation(grid, workspace.coarseSpace, workspace.solution, solverChunkSize, workQueue);
}

} // namespace derivean::simulation::columnFracture::detail
