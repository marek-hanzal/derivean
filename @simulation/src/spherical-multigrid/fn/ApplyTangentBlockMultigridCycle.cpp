#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {

constexpr std::size_t parallelBlockChunkSize = 2048U;
// Piecewise-constant aggregation Galerkin coarsening (P0^T A P0) overestimates smooth-mode energy by ~2x per level
// (Notay 2010, Theorem 2.1); scaling the coarse correction by 1.8 cancels per-level energy inflation while keeping
// the symmetric two-grid preconditioner (2S - SAS) + alpha (I - SA) P M_c P^T (I - AS) strictly SPD for all alpha > 0.
constexpr double coarseCorrectionOverrelaxation = 1.8;

template <typename Callback>
void dispatchBlockCells(std::size_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && cellCount >= parallelBlockSmoothingCellThreshold) {
        const std::size_t chunkCount = (cellCount + parallelBlockChunkSize - 1U) / parallelBlockChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCell = chunkIndex * parallelBlockChunkSize;
            const std::size_t endCell = std::min(beginCell + parallelBlockChunkSize, cellCount);
            callback(beginCell, endCell);
        });
    } else {
        callback(0U, cellCount);
    }
}

void restrictBlockResidual(std::span<const double> fineResidual, const SphericalHierarchyTransfer& transfer,
                           std::span<double> coarseRightHandSide, core::WorkQueue* workQueue) {
    const auto& childOffsets = transfer.fineChildrenOffsetsByCoarseCell;
    const auto& fineChildren = transfer.fineChildrenByCoarseCell;
    dispatchBlockCells(
        transfer.coarseCellCount, workQueue, [&](std::size_t beginCoarse, std::size_t endCoarse) noexcept {
            for (std::size_t coarseCell = beginCoarse; coarseCell < endCoarse; ++coarseCell) {
                double sumEast = 0.0;
                double sumNorth = 0.0;
                const std::uint32_t beginSlot = childOffsets[coarseCell];
                const std::uint32_t endSlot = childOffsets[coarseCell + 1U];
                for (std::uint32_t slot = beginSlot; slot < endSlot; ++slot) {
                    const std::uint32_t fineCell = fineChildren[slot];
                    const double residualEast = fineResidual[static_cast<std::size_t>(fineCell) * 2U];
                    const double residualNorth = fineResidual[static_cast<std::size_t>(fineCell) * 2U + 1U];
                    const Block2x2& rotation = transfer.coarseToFineTangentRotations[fineCell];
                    sumEast += rotation[0] * residualEast + rotation[2] * residualNorth;
                    sumNorth += rotation[1] * residualEast + rotation[3] * residualNorth;
                }
                coarseRightHandSide[coarseCell * 2U] = sumEast;
                coarseRightHandSide[coarseCell * 2U + 1U] = sumNorth;
            }
        });
}

void prolongAndAddBlockCorrection(std::span<const double> coarseCorrection, const SphericalHierarchyTransfer& transfer,
                                  std::span<double> fineSolution, core::WorkQueue* workQueue) {
    dispatchBlockCells(transfer.fineCellCount, workQueue, [&](std::size_t beginFine, std::size_t endFine) noexcept {
        for (std::size_t fineCell = beginFine; fineCell < endFine; ++fineCell) {
            const std::size_t coarseBase = static_cast<std::size_t>(transfer.parentCoarseCellByFineCell[fineCell]) * 2U;
            const double coarseEast = coarseCorrection[coarseBase];
            const double coarseNorth = coarseCorrection[coarseBase + 1U];
            const Block2x2& rotation = transfer.coarseToFineTangentRotations[fineCell];
            fineSolution[fineCell * 2U] +=
                coarseCorrectionOverrelaxation * (rotation[0] * coarseEast + rotation[1] * coarseNorth);
            fineSolution[fineCell * 2U + 1U] +=
                coarseCorrectionOverrelaxation * (rotation[2] * coarseEast + rotation[3] * coarseNorth);
        }
    });
}

[[nodiscard]] TangentBlockMatrixView viewCoarseBlockLevel(const TangentBlockMultigridLevel& level) noexcept {
    return TangentBlockMatrixView{
        .cellCount = level.cellCount,
        .diagonalBlocks = level.diagonalBlocks,
        .rowOffsets = level.rowOffsets,
        .neighborCells = level.neighborCells,
        .offDiagonalBlocks = level.offDiagonalBlocks,
    };
}

void runCoarseBlockCycle(std::size_t coarseLevelIndex, const TangentBlockMultigridHierarchy& hierarchy,
                         std::span<const double> rightHandSide, std::span<double> solution,
                         TangentBlockMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& level = hierarchy.coarseLevels[coarseLevelIndex];
    const TangentBlockMatrixView matrix = viewCoarseBlockLevel(level);
    if (coarseLevelIndex == 0U) {
        if (hierarchy.hasCoarsestCholesky) {
            solveDenseCholesky(hierarchy.coarsestCholesky, rightHandSide, solution);
            return;
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            runBlockGaussSeidelSweep(matrix, level.inverseDiagonalBlocks, rightHandSide, solution, false);
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            runBlockGaussSeidelSweep(matrix, level.inverseDiagonalBlocks, rightHandSide, solution, true);
        }
        return;
    }

    applyBlockPreSmooth(matrix, level.inverseDiagonalBlocks, rightHandSide, solution, workspace.smootherScratch,
                        workQueue);
    const std::size_t nextCoarseIndex = coarseLevelIndex - 1U;
    const auto& transfer = hierarchy.geometry->transfersToCoarser[nextCoarseIndex];
    auto& localResidual = workspace.coarseResiduals[coarseLevelIndex];
    auto& nextRightHandSide = workspace.coarseRightHandSides[nextCoarseIndex];
    auto& nextSolution = workspace.coarseSolutions[nextCoarseIndex];

    computeBlockResidual(matrix, rightHandSide, solution, localResidual, workQueue);
    restrictBlockResidual(localResidual, transfer, nextRightHandSide, workQueue);
    std::ranges::fill(nextSolution, 0.0);
    const std::uint32_t repetitions =
        (nextCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseBlockCycle(nextCoarseIndex, hierarchy, nextRightHandSide, nextSolution, workspace, workQueue);
    }
    prolongAndAddBlockCorrection(nextSolution, transfer, solution, workQueue);
    applyBlockPostSmooth(matrix, level.inverseDiagonalBlocks, rightHandSide, solution, workspace.smootherScratch,
                         workQueue);
}

} // namespace

void applyTangentBlockMultigridPreconditioner(const TangentBlockMatrixView& finestMatrix,
                                              const TangentBlockMultigridHierarchy& hierarchy,
                                              std::span<const double> rightHandSide, std::span<double> solutionOut,
                                              TangentBlockMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    if (finestMatrix.cellCount == 0U) {
        return;
    }
    if (hierarchy.coarseLevels.empty()) {
        std::ranges::fill(solutionOut, 0.0);
        runBlockGaussSeidelSweep(finestMatrix, hierarchy.finestInverseDiagonalBlocks, rightHandSide, solutionOut,
                                 false);
        runBlockGaussSeidelSweep(finestMatrix, hierarchy.finestInverseDiagonalBlocks, rightHandSide, solutionOut, true);
        return;
    }

    const std::size_t coarseCount = hierarchy.coarseLevels.size();
    if (workspace.coarseRightHandSides.size() != coarseCount) {
        workspace.coarseRightHandSides.resize(coarseCount);
        workspace.coarseSolutions.resize(coarseCount);
        workspace.coarseResiduals.resize(coarseCount);
        for (std::size_t level = 0U; level < coarseCount; ++level) {
            const std::size_t scalarSize = static_cast<std::size_t>(hierarchy.coarseLevels[level].cellCount) * 2U;
            workspace.coarseRightHandSides[level].resize(scalarSize, 0.0);
            workspace.coarseSolutions[level].resize(scalarSize, 0.0);
            workspace.coarseResiduals[level].resize(scalarSize, 0.0);
        }
    }
    const std::size_t finestScalars = static_cast<std::size_t>(finestMatrix.cellCount) * 2U;
    if (workspace.finestResidual.size() != finestScalars) {
        workspace.finestResidual.resize(finestScalars, 0.0);
    }
    if (finestMatrix.cellCount < parallelBlockSmoothingCellThreshold) {
        std::ranges::fill(solutionOut, 0.0);
    }

    applyBlockPreSmooth(finestMatrix, hierarchy.finestInverseDiagonalBlocks, rightHandSide, solutionOut,
                        workspace.smootherScratch, workQueue);
    const std::size_t topCoarseIndex = coarseCount - 1U;
    const auto& topTransfer = hierarchy.geometry->transfersToCoarser[topCoarseIndex];
    computeBlockResidual(finestMatrix, rightHandSide, solutionOut, workspace.finestResidual, workQueue);
    restrictBlockResidual(workspace.finestResidual, topTransfer, workspace.coarseRightHandSides[topCoarseIndex],
                          workQueue);
    std::ranges::fill(workspace.coarseSolutions[topCoarseIndex], 0.0);
    const std::uint32_t repetitions =
        (topCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseBlockCycle(topCoarseIndex, hierarchy, workspace.coarseRightHandSides[topCoarseIndex],
                            workspace.coarseSolutions[topCoarseIndex], workspace, workQueue);
    }
    prolongAndAddBlockCorrection(workspace.coarseSolutions[topCoarseIndex], topTransfer, solutionOut, workQueue);
    applyBlockPostSmooth(finestMatrix, hierarchy.finestInverseDiagonalBlocks, rightHandSide, solutionOut,
                         workspace.smootherScratch, workQueue);
}

} // namespace derivean::simulation::sphericalMultigrid
