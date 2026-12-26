// Spherical geometric multigrid V-cycle using barycentric P1/P1^T 2D transfers and deterministic radial transfers.
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include "spherical-multigrid/fn/ScalarConjugateGradientKernelsInternal.hpp"
#include "spherical-multigrid/fn/SmoothScalarMultigridLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {

constexpr std::size_t parallelScalarTransferChunkCells = 2048U;
constexpr double scalarVcycleThreeDimensionalOverrelaxation = 1.65;

template <typename Callback>
void dispatchScalarColumns(std::size_t columnCount, std::uint32_t radialLayerCount, core::WorkQueue* workQueue,
                           Callback&& callback) {
    const std::size_t layers = static_cast<std::size_t>(std::max<std::uint32_t>(radialLayerCount, 1U));
    const std::size_t totalCells = columnCount * layers;
    if (workQueue != nullptr && totalCells >= parallelScalarSmoothingCellThreshold) {
        const std::size_t chunkBudget =
            (totalCells >= 20000U) ? parallelScalarTransferChunkCells : ((totalCells >= 8192U) ? 1024U : 256U);
        const std::size_t columnsPerChunk = std::max<std::size_t>(1U, chunkBudget / layers);
        const std::size_t chunkCount = (columnCount + columnsPerChunk - 1U) / columnsPerChunk;
        if (chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * columnsPerChunk;
                callback(begin, std::min(begin + columnsPerChunk, columnCount));
            });
            return;
        }
    }
    callback(0U, columnCount);
}

[[nodiscard]] double computeScalarCoarseCorrectionScale(const ScalarMultigridHierarchy& hierarchy) noexcept {
    if (hierarchy.coarseCycleCount != 1U || hierarchy.radialLayerCount <= 1U) {
        return 1.0;
    }
    return scalarVcycleThreeDimensionalOverrelaxation;
}

void restrictScalarResidual(std::span<const double> fineResidual, bool hasCentralCore, std::uint32_t radialLayerCount,
                            const SphericalHierarchyTransfer& transfer, std::span<double> coarseRightHandSide,
                            core::WorkQueue* workQueue) {
    const double* fineData = fineResidual.data();
    double* coarseData = coarseRightHandSide.data();
    if (!hasCentralCore && radialLayerCount == 1U && transfer.barycentricCoarseCells.size() == transfer.fineCellCount &&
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
    const std::size_t cellOffset = hasCentralCore ? 1U : 0U;
    if (hasCentralCore) {
        coarseRightHandSide[0] = fineResidual[0];
    }
    const auto& childOffsets = transfer.fineChildrenOffsetsByCoarseCell;
    const auto& fineChildren = transfer.fineChildrenByCoarseCell;
    dispatchScalarColumns(
        transfer.coarseCellCount, radialLayerCount, workQueue,
        [&](std::size_t beginColumn, std::size_t endColumn) noexcept {
            for (std::size_t coarseColumn = beginColumn; coarseColumn < endColumn; ++coarseColumn) {
                const std::size_t coarseBase = cellOffset + coarseColumn * radialLayerCount;
                const std::uint32_t childBegin = childOffsets[coarseColumn];
                const std::uint32_t childEnd = childOffsets[coarseColumn + 1U];
                for (std::size_t layer = 0U; layer < radialLayerCount; ++layer) {
                    double sum = 0.0;
                    for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
                        sum += fineData[cellOffset + static_cast<std::size_t>(fineChildren[slot]) * radialLayerCount +
                                        layer];
                    }
                    coarseData[coarseBase + layer] = sum;
                }
            }
        });
}

void prolongAndAddScalarCorrection(std::span<const double> coarseCorrection, bool hasCentralCore,
                                   std::uint32_t radialLayerCount, double correctionScale,
                                   const SphericalHierarchyTransfer& transfer, std::span<double> fineSolution,
                                   core::WorkQueue* workQueue) {
    const double* coarseData = coarseCorrection.data();
    double* fineData = fineSolution.data();
    if (!hasCentralCore && radialLayerCount == 1U && transfer.barycentricCoarseCells.size() == transfer.fineCellCount &&
        transfer.barycentricWeights.size() == transfer.fineCellCount) {
        const auto* vertices = transfer.barycentricCoarseCells.data();
        const auto* weights = transfer.barycentricWeights.data();
        core::WorkQueue* activeQueue = (transfer.fineCellCount >= 16384U) ? workQueue : nullptr;
        dispatchScalarColumns(
            transfer.fineCellCount, 1U, activeQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t fineCell = beginCell; fineCell < endCell; ++fineCell) {
                    fineData[fineCell] += correctionScale * (weights[fineCell][0] * coarseData[vertices[fineCell][0]] +
                                                             weights[fineCell][1] * coarseData[vertices[fineCell][1]] +
                                                             weights[fineCell][2] * coarseData[vertices[fineCell][2]]);
                }
            });
        return;
    }
    const std::size_t cellOffset = hasCentralCore ? 1U : 0U;
    if (hasCentralCore) {
        fineSolution[0] += correctionScale * coarseCorrection[0];
    }
    const auto& parentColumns = transfer.parentCoarseCellByFineCell;
    dispatchScalarColumns(parentColumns.size(), radialLayerCount, workQueue,
                          [&](std::size_t beginColumn, std::size_t endColumn) noexcept {
                              for (std::size_t fineColumn = beginColumn; fineColumn < endColumn; ++fineColumn) {
                                  const std::size_t fineBase = cellOffset + fineColumn * radialLayerCount;
                                  const std::size_t coarseBase =
                                      cellOffset +
                                      static_cast<std::size_t>(parentColumns[fineColumn]) * radialLayerCount;
                                  for (std::size_t layer = 0U; layer < radialLayerCount; ++layer) {
                                      fineData[fineBase + layer] += correctionScale * coarseData[coarseBase + layer];
                                  }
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
        level.cellCount,       level.columnCount, hierarchy.radialLayerCount, hierarchy.hasCentralCore,  1.0,
        level.diagonalEntries, level.rowOffsets,  level.neighborCells,        level.neighborConductances};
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
    restrictScalarResidual(fineResidual, hierarchy.hasCentralCore, hierarchy.radialLayerCount, transfer,
                           workspace.coarseRightHandSides[targetCoarseIndex], workQueue);
    std::ranges::fill(workspace.coarseSolutions[targetCoarseIndex], 0.0);
    const std::uint32_t repetitions =
        (targetCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseCycle(targetCoarseIndex, hierarchy, workspace.coarseRightHandSides[targetCoarseIndex],
                       workspace.coarseSolutions[targetCoarseIndex], workspace, workQueue);
    }
    prolongAndAddScalarCorrection(workspace.coarseSolutions[targetCoarseIndex], hierarchy.hasCentralCore,
                                  hierarchy.radialLayerCount, computeScalarCoarseCorrectionScale(hierarchy), transfer,
                                  fineSolution, workQueue);
}

} // namespace

void applyScalarMultigridPreconditioner(const ScalarMatrixView& finestMatrix, const ScalarMultigridHierarchy& hierarchy,
                                        std::span<const double> rightHandSide, std::span<double> solutionOut,
                                        ScalarMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    std::vector<double> unusedChunkDotSums;
    static_cast<void>(detail::applyScalarMultigridPreconditionerAndDotProduct(
        finestMatrix, hierarchy, rightHandSide, solutionOut, workspace, unusedChunkDotSums, workQueue));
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
        for (std::size_t level = 0U; level < coarseCount; ++level) {
            const std::size_t size = hierarchy.coarseLevels[level].cellCount;
            workspace.coarseRightHandSides[level].resize(size, 0.0);
            workspace.coarseSolutions[level].resize(size, 0.0);
            workspace.coarseResiduals[level].resize(size, 0.0);
        }
    }
    workspace.finestResidual.resize(finestMatrix.cellCount, 0.0);
    const std::size_t topIndex = coarseCount - 1U;
    const bool useFusedFinest = !hierarchy.hasCentralCore && hierarchy.radialLayerCount == 1U &&
                                finestMatrix.cellCount >= parallelScalarSmoothingCellThreshold;
    std::span<double> activeSolution = solutionOut;
    if (useFusedFinest) {
        workspace.smootherScratch.resize(std::max(workspace.smootherScratch.size(), finestMatrix.cellCount), 0.0);
        activeSolution = std::span<double>{workspace.smootherScratch.data(), finestMatrix.cellCount};
        applyFusedScalarPreSmoothAndResidual(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide,
                                             activeSolution, workspace.finestResidual, workQueue);
    } else {
        if (finestMatrix.cellCount < parallelScalarSmoothingCellThreshold) {
            std::ranges::fill(solutionOut, 0.0);
        }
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
