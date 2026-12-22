#include "column-fracture/fn/MembraneSolverOperators.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {
namespace {

void addCoarseRigidPlateVelocity(std::int32_t plateIndex, const CompactCoarseTangentFrame& frame,
                                 const double* coarseEulerPointer, double& velocityEastInOut,
                                 double& velocityNorthInOut) noexcept {
    if (plateIndex < 0) {
        return;
    }
    const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
    const double omegaX = coarseEulerPointer[offset + 0U];
    const double omegaY = coarseEulerPointer[offset + 1U];
    const double omegaZ = coarseEulerPointer[offset + 2U];
    velocityEastInOut += omegaX * static_cast<double>(frame.northX) + omegaY * static_cast<double>(frame.northY) +
                         omegaZ * static_cast<double>(frame.northZ);
    velocityNorthInOut -= omegaX * static_cast<double>(frame.eastX) + omegaY * static_cast<double>(frame.eastY) +
                          omegaZ * static_cast<double>(frame.eastZ);
}

template <bool InitializeSearch>
void runSearchDirectionUpdate(std::uint32_t cellCount, bool useCoarseSpace, double searchBeta,
                              MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto* preconditionedPointer = workspace.preconditioned.data();
    const auto* coarseFramePointer = workspace.geometry->coarseTangentFrames.data();
    const std::int32_t* platePointer = useCoarseSpace ? workspace.coarseSpace.cellPlateIndices.data() : nullptr;
    const double* coarseEulerPointer = useCoarseSpace ? workspace.coarseSpace.coarseEulerVector.data() : nullptr;
    auto* searchPointer = workspace.search.data();

    dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            double preconditionedEast = preconditionedPointer[cellIndex].east;
            double preconditionedNorth = preconditionedPointer[cellIndex].north;
            if (useCoarseSpace) {
                addCoarseRigidPlateVelocity(platePointer[cellIndex], coarseFramePointer[cellIndex], coarseEulerPointer,
                                            preconditionedEast, preconditionedNorth);
            }
            if constexpr (InitializeSearch) {
                (void)searchBeta;
                searchPointer[cellIndex] = TangentVector2D{.east = preconditionedEast, .north = preconditionedNorth};
            } else {
                searchPointer[cellIndex].east = preconditionedEast + searchPointer[cellIndex].east * searchBeta;
                searchPointer[cellIndex].north = preconditionedNorth + searchPointer[cellIndex].north * searchBeta;
            }
        }
    });
}

template <bool AdvanceSolution>
void runResidualChunksAndCoarseTorque(std::uint32_t cellCount, bool hasValidMultigrid, bool useCoarseSpace,
                                      double stepAlpha, MembraneSolverWorkspace& workspace,
                                      core::WorkQueue* workQueue) {
    const std::size_t coarseDimension =
        useCoarseSpace ? static_cast<std::size_t>(workspace.coarseSpace.plateCount) * 3U : 0U;
    const auto* actionPointer = workspace.action.data();
    const auto* inversePointer = workspace.inverseBlocks.data();
    const auto* coarseFramePointer = workspace.geometry->coarseTangentFrames.data();
    const std::int32_t* platePointer = useCoarseSpace ? workspace.coarseSpace.cellPlateIndices.data() : nullptr;
    auto* residualPointer = workspace.residual.data();
    auto* preconditionedPointer = workspace.preconditioned.data();
    double* chunkTorqueBufferPointer = useCoarseSpace ? workspace.coarseSpace.chunkPlateTorqueBuffer.data() : nullptr;
    double* chunkResidualSumsPointer = workspace.chunkResidualSums.data();
    double* chunkRhoSumsPointer = workspace.chunkRhoSums.data();
    double* chunkMaximumAbsoluteResidualPointer = workspace.chunkMaximumAbsoluteResidual.data();

    if constexpr (!AdvanceSolution) {
        (void)stepAlpha;
    }

    dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localResidual{};
            world::CompensatedSum localRho{};
            double* localTorque = useCoarseSpace ? (chunkTorqueBufferPointer + chunkIndex * coarseDimension) : nullptr;
            if (localTorque != nullptr) {
                std::fill(localTorque, localTorque + coarseDimension, 0.0);
            }
            const auto updateCellResidual = [&](std::uint32_t cellIndex) noexcept -> TangentVector2D {
                double residualEast = 0.0;
                double residualNorth = 0.0;
                if constexpr (AdvanceSolution) {
                    const auto searchVector = workspace.search[cellIndex];
                    const auto actionVector = actionPointer[cellIndex];
                    workspace.solution[cellIndex].east += searchVector.east * stepAlpha;
                    workspace.solution[cellIndex].north += searchVector.north * stepAlpha;
                    residualEast = residualPointer[cellIndex].east - actionVector.east * stepAlpha;
                    residualNorth = residualPointer[cellIndex].north - actionVector.north * stepAlpha;
                } else {
                    residualEast = residualPointer[cellIndex].east - actionPointer[cellIndex].east;
                    residualNorth = residualPointer[cellIndex].north - actionPointer[cellIndex].north;
                }
                const TangentVector2D updatedResidual{.east = residualEast, .north = residualNorth};
                residualPointer[cellIndex] = updatedResidual;
                world::accumulate(localResidual, residualEast * residualEast + residualNorth * residualNorth);
                if (localTorque != nullptr) {
                    accumulateCoarsePlateTorque(platePointer[cellIndex], coarseFramePointer[cellIndex], residualEast,
                                                residualNorth, localTorque);
                }
                return updatedResidual;
            };
            if (hasValidMultigrid) {
                double localMaximumAbsolute = 0.0;
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const TangentVector2D updatedResidual = updateCellResidual(cellIndex);
                    localMaximumAbsolute = std::max(localMaximumAbsolute, std::max(std::abs(updatedResidual.east),
                                                                                   std::abs(updatedResidual.north)));
                }
                chunkMaximumAbsoluteResidualPointer[chunkIndex] = localMaximumAbsolute;
            } else {
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const TangentVector2D updatedResidual = updateCellResidual(cellIndex);
                    const auto inverseBlock = inversePointer[cellIndex];
                    const double preconditionedEast =
                        inverseBlock.eastEast * updatedResidual.east + inverseBlock.eastNorth * updatedResidual.north;
                    const double preconditionedNorth =
                        inverseBlock.eastNorth * updatedResidual.east + inverseBlock.northNorth * updatedResidual.north;
                    preconditionedPointer[cellIndex] =
                        TangentVector2D{.east = preconditionedEast, .north = preconditionedNorth};
                    world::accumulate(localRho, updatedResidual.east * preconditionedEast +
                                                    updatedResidual.north * preconditionedNorth);
                }
                chunkRhoSumsPointer[chunkIndex] = world::combined(localRho);
            }
            chunkResidualSumsPointer[chunkIndex] = world::combined(localResidual);
        });
}

} // namespace

void initializeSearchDirectionFromPreconditioned(std::uint32_t cellCount, bool useCoarseSpace,
                                                 MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    runSearchDirectionUpdate<true>(cellCount, useCoarseSpace, 0.0, workspace, workQueue);
}

void updateSearchDirectionFromPreconditioned(std::uint32_t cellCount, bool useCoarseSpace, double searchBeta,
                                             MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    runSearchDirectionUpdate<false>(cellCount, useCoarseSpace, searchBeta, workspace, workQueue);
}

void computeInitialResidualAndCoarseTorque(std::uint32_t cellCount, bool hasValidMultigrid, bool useCoarseSpace,
                                           MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    runResidualChunksAndCoarseTorque<false>(cellCount, hasValidMultigrid, useCoarseSpace, 0.0, workspace, workQueue);
}

void advanceSolutionResidualAndCoarseTorque(std::uint32_t cellCount, bool hasValidMultigrid, bool useCoarseSpace,
                                            double stepAlpha, MembraneSolverWorkspace& workspace,
                                            core::WorkQueue* workQueue) {
    runResidualChunksAndCoarseTorque<true>(cellCount, hasValidMultigrid, useCoarseSpace, stepAlpha, workspace,
                                           workQueue);
}

} // namespace derivean::simulation::columnFracture::detail
