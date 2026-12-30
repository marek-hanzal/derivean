// Spherical geometric multigrid cycle using barycentric P1/P1^T 2D transfers on the spherical Voronoi hierarchy.
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include "spherical-multigrid/fn/ScalarConjugateGradientKernelsInternal.hpp"
#include "spherical-multigrid/fn/SmoothScalarMultigridLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {

constexpr std::size_t parallelScalarTransferChunkCells = 2048U;

template <typename Callback>
void dispatchScalarCells(std::size_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && cellCount >= parallelScalarSmoothingCellThreshold) {
        const std::size_t chunkSize =
            (cellCount >= 20000U) ? parallelScalarTransferChunkCells : ((cellCount >= 8192U) ? 1024U : 256U);
        const std::size_t chunkCount = (cellCount + chunkSize - 1U) / chunkSize;
        if (chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * chunkSize;
                callback(begin, std::min(begin + chunkSize, cellCount));
            });
            return;
        }
    }
    callback(0U, cellCount);
}

void restrictScalarResidual(std::span<const double> fineResidual, const SphericalHierarchyTransfer& transfer,
                            std::span<double> coarseRightHandSide, core::WorkQueue* workQueue) {
    const double* fineData = fineResidual.data();
    double* coarseData = coarseRightHandSide.data();
    if (transfer.barycentricSupportOffsetsByCoarseCell.size() ==
        static_cast<std::size_t>(transfer.coarseCellCount) + 1U) {
        const auto* supportOffsets = transfer.barycentricSupportOffsetsByCoarseCell.data();
        const auto* supportFineCells = transfer.barycentricFineCellsByCoarseCell.data();
        const auto* supportWeights = transfer.barycentricFineWeightsByCoarseCell.data();
        core::WorkQueue* activeQueue = (transfer.fineCellCount >= 16384U) ? workQueue : nullptr;
        dispatchScalarCells(transfer.coarseCellCount, activeQueue,
                            [&](std::size_t beginCell, std::size_t endCell) noexcept {
                                for (std::size_t coarseCell = beginCell; coarseCell < endCell; ++coarseCell) {
                                    const std::uint32_t slotBegin = supportOffsets[coarseCell];
                                    const std::uint32_t slotEnd = supportOffsets[coarseCell + 1U];
                                    double sum = 0.0;
                                    for (std::uint32_t slot = slotBegin; slot < slotEnd; ++slot) {
                                        sum += supportWeights[slot] * fineData[supportFineCells[slot]];
                                    }
                                    coarseData[coarseCell] = sum;
                                }
                            });
        return;
    }
    if (transfer.barycentricCoarseCells.size() == transfer.fineCellCount &&
        transfer.barycentricWeights.size() == transfer.fineCellCount) {
        std::ranges::fill(coarseRightHandSide, 0.0);
        const auto* vertices = transfer.barycentricCoarseCells.data();
        const auto* weights = transfer.barycentricWeights.data();
        for (std::size_t fineCell = 0U; fineCell < transfer.fineCellCount; ++fineCell) {
            const double value = fineData[fineCell];
            coarseData[vertices[fineCell][0]] += weights[fineCell][0] * value;
            coarseData[vertices[fineCell][1]] += weights[fineCell][1] * value;
            coarseData[vertices[fineCell][2]] += weights[fineCell][2] * value;
        }
        return;
    }
    const auto& childOffsets = transfer.fineChildrenOffsetsByCoarseCell;
    const auto& fineChildren = transfer.fineChildrenByCoarseCell;
    dispatchScalarCells(transfer.coarseCellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t coarseCell = beginCell; coarseCell < endCell; ++coarseCell) {
            const std::uint32_t childBegin = childOffsets[coarseCell];
            const std::uint32_t childEnd = childOffsets[coarseCell + 1U];
            double sum = 0.0;
            for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
                sum += fineData[fineChildren[slot]];
            }
            coarseData[coarseCell] = sum;
        }
    });
}

void prolongAndAddScalarCorrection(std::span<const double> coarseCorrection, const SphericalHierarchyTransfer& transfer,
                                   std::span<double> fineSolution, core::WorkQueue* workQueue) {
    const double* coarseData = coarseCorrection.data();
    double* fineData = fineSolution.data();
    if (transfer.barycentricCoarseCells.size() == transfer.fineCellCount &&
        transfer.barycentricWeights.size() == transfer.fineCellCount) {
        const auto* vertices = transfer.barycentricCoarseCells.data();
        const auto* weights = transfer.barycentricWeights.data();
        core::WorkQueue* activeQueue = (transfer.fineCellCount >= 16384U) ? workQueue : nullptr;
        dispatchScalarCells(transfer.fineCellCount, activeQueue,
                            [&](std::size_t beginCell, std::size_t endCell) noexcept {
                                for (std::size_t fineCell = beginCell; fineCell < endCell; ++fineCell) {
                                    fineData[fineCell] += weights[fineCell][0] * coarseData[vertices[fineCell][0]] +
                                                          weights[fineCell][1] * coarseData[vertices[fineCell][1]] +
                                                          weights[fineCell][2] * coarseData[vertices[fineCell][2]];
                                }
                            });
        return;
    }
    const auto& parentCells = transfer.parentCoarseCellByFineCell;
    dispatchScalarCells(parentCells.size(), workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t fineCell = beginCell; fineCell < endCell; ++fineCell) {
            fineData[fineCell] += coarseData[parentCells[fineCell]];
        }
    });
}

void executeCoarseSubcycle(std::size_t targetCoarseIndex, const ScalarMultigridHierarchy& hierarchy,
                           std::span<const double> fineResidual, std::span<double> fineSolution,
                           ScalarMultigridWorkspace& workspace, core::WorkQueue* workQueue);

void runCoarseCycle(std::size_t coarseLevelIndex, const ScalarMultigridHierarchy& hierarchy,
                    std::span<const double> rightHandSide, std::span<double> solution,
                    ScalarMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& level = hierarchy.coarseLevels[coarseLevelIndex];
    const ScalarMatrixView matrix{
        .cellCount = level.cellCount,
        .columnCount = level.columnCount,
        .conductanceScale = 1.0,
        .diagonalEntries = level.diagonalEntries,
        .rowOffsets = level.rowOffsets,
        .neighborCells = level.neighborCells,
        .neighborConductances = level.neighborConductances,
    };
    if (coarseLevelIndex == 0U) {
        if (hierarchy.hasCoarsestCholesky) {
            solveDenseCholesky(hierarchy.coarsestCholesky, rightHandSide, solution);
            return;
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            runScalarGaussSeidelSweep(matrix, level.inverseDiagonalEntries, rightHandSide, solution, false);
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            runScalarGaussSeidelSweep(matrix, level.inverseDiagonalEntries, rightHandSide, solution, true);
        }
        return;
    }
    applyScalarPreSmooth(matrix, level.inverseDiagonalEntries, rightHandSide, solution, workspace.smootherScratch,
                         workQueue);
    computeScalarResidual(matrix, rightHandSide, solution, workspace.coarseResiduals[coarseLevelIndex], workQueue);
    executeCoarseSubcycle(coarseLevelIndex - 1U, hierarchy, workspace.coarseResiduals[coarseLevelIndex], solution,
                          workspace, workQueue);
    applyScalarPostSmooth(matrix, level.inverseDiagonalEntries, rightHandSide, solution, workspace.smootherScratch,
                          workQueue);
}

void executeCoarseSubcycle(std::size_t targetCoarseIndex, const ScalarMultigridHierarchy& hierarchy,
                           std::span<const double> fineResidual, std::span<double> fineSolution,
                           ScalarMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& transfer = hierarchy.geometry->transfersToCoarser[targetCoarseIndex];
    restrictScalarResidual(fineResidual, transfer, workspace.coarseRightHandSides[targetCoarseIndex], workQueue);
    std::ranges::fill(workspace.coarseSolutions[targetCoarseIndex], 0.0);
    const std::uint32_t repetitions =
        (targetCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseCycle(targetCoarseIndex, hierarchy, workspace.coarseRightHandSides[targetCoarseIndex],
                       workspace.coarseSolutions[targetCoarseIndex], workspace, workQueue);
    }
    prolongAndAddScalarCorrection(workspace.coarseSolutions[targetCoarseIndex], transfer, fineSolution, workQueue);
}

} // namespace

void applyScalarMultigridPreconditioner(const ScalarMatrixView& finestMatrix, const ScalarMultigridHierarchy& hierarchy,
                                        std::span<const double> rightHandSide, std::span<double> solutionOut,
                                        ScalarMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    static_cast<void>(detail::applyScalarMultigridPreconditionerAndDotProduct(
        finestMatrix, hierarchy, rightHandSide, solutionOut, workspace, workspace.chunkDotSums, workQueue));
}

namespace detail {

double applyScalarMultigridPreconditionerAndDotProduct(const ScalarMatrixView& finestMatrix,
                                                       const ScalarMultigridHierarchy& hierarchy,
                                                       std::span<const double> rightHandSide,
                                                       std::span<double> solutionOut,
                                                       ScalarMultigridWorkspace& workspace,
                                                       std::vector<double>& chunkDotSums, core::WorkQueue* workQueue) {
    if (finestMatrix.cellCount == 0U) {
        return 0.0;
    }
    if (hierarchy.coarseLevels.empty()) {
        std::ranges::fill(solutionOut, 0.0);
        runScalarGaussSeidelSweep(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide, solutionOut,
                                  false);
        runScalarGaussSeidelSweep(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide, solutionOut,
                                  true);
        return computeDeterministicSimdDotProduct(rightHandSide, solutionOut, chunkDotSums, workQueue);
    }
    const std::size_t coarseCount = hierarchy.coarseLevels.size();
    if (workspace.coarseRightHandSides.size() != coarseCount) {
        workspace.coarseRightHandSides.resize(coarseCount);
        workspace.coarseSolutions.resize(coarseCount);
        workspace.coarseResiduals.resize(coarseCount);
    }
    for (std::size_t level = 0U; level < coarseCount; ++level) {
        const std::size_t size = hierarchy.coarseLevels[level].cellCount;
        if (workspace.coarseRightHandSides[level].size() != size) {
            workspace.coarseRightHandSides[level].resize(size, 0.0);
            workspace.coarseSolutions[level].resize(size, 0.0);
            workspace.coarseResiduals[level].resize(size, 0.0);
        }
    }
    workspace.finestResidual.resize(finestMatrix.cellCount, 0.0);
    const std::size_t topIndex = coarseCount - 1U;
    const bool useFusedFinest = finestMatrix.cellCount >= parallelScalarSmoothingCellThreshold;
    std::span<double> activeSolution = solutionOut;
    if (useFusedFinest) {
        workspace.finestFusedSolution.resize(finestMatrix.cellCount, 0.0);
        activeSolution = std::span<double>{workspace.finestFusedSolution.data(), finestMatrix.cellCount};
        applyFusedScalarPreSmoothAndResidual(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide,
                                             activeSolution, workspace.finestResidual, workQueue);
    } else {
        std::ranges::fill(solutionOut, 0.0);
        applyScalarPreSmooth(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide, solutionOut,
                             workspace.smootherScratch, workQueue);
        computeScalarResidual(finestMatrix, rightHandSide, solutionOut, workspace.finestResidual, workQueue);
    }
    executeCoarseSubcycle(topIndex, hierarchy, workspace.finestResidual, activeSolution, workspace, workQueue);
    if (useFusedFinest) {
        return applyFusedScalarPostSmoothAndDotProduct(finestMatrix, hierarchy.finestInverseDiagonalEntries,
                                                       rightHandSide, activeSolution, solutionOut, chunkDotSums,
                                                       workQueue);
    }
    applyScalarPostSmooth(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide, solutionOut,
                          workspace.smootherScratch, workQueue);
    return computeDeterministicSimdDotProduct(rightHandSide, solutionOut, chunkDotSums, workQueue);
}

} // namespace detail
} // namespace derivean::simulation::sphericalMultigrid
