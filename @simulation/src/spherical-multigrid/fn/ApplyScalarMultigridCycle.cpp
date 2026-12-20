// Spherical geometric multigrid V-cycle using portable Google Highway SIMD radial-layer restriction/prolongation
// (docs/credits.md).
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include "spherical-multigrid/fn/SmoothScalarMultigridLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {

constexpr std::size_t parallelScalarTransferChunkCells = 2048U;
// Piecewise-constant aggregation Galerkin coarsening (P0^T A P0) overestimates smooth horizontal-mode energy by ~2x
// per level (Notay 2010, Theorem 2.1; docs/credits.md). Scaling V-cycle coarse corrections cancels per-level energy
// inflation while keeping the symmetric two-grid preconditioner strictly SPD for all alpha > 0.
constexpr double scalarVcycleTwoDimensionalOverrelaxation = 1.8;
constexpr double scalarVcycleThreeDimensionalOverrelaxation = 1.65;

template <typename Callback>
void dispatchScalarColumns(std::size_t columnCount, std::uint32_t radialLayerCount, core::WorkQueue* workQueue,
                           Callback&& callback) {
    const std::size_t totalCells =
        columnCount * static_cast<std::size_t>(std::max<std::uint32_t>(radialLayerCount, 1U));
    if (workQueue != nullptr && totalCells >= parallelScalarSmoothingCellThreshold) {
        const std::size_t chunkBudget =
            (totalCells >= 20000U) ? parallelScalarTransferChunkCells : ((totalCells >= 8192U) ? 1024U : 256U);
        const std::size_t columnsPerChunk = std::max<std::size_t>(
            1U, chunkBudget / static_cast<std::size_t>(std::max<std::uint32_t>(radialLayerCount, 1U)));
        const std::size_t chunkCount = (columnCount + columnsPerChunk - 1U) / columnsPerChunk;
        if (chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * columnsPerChunk;
                const std::size_t end = std::min(begin + columnsPerChunk, columnCount);
                callback(begin, end);
            });
            return;
        }
    }
    callback(0U, columnCount);
}

[[nodiscard]] double computeScalarCoarseCorrectionScale(const ScalarMultigridHierarchy& hierarchy) noexcept {
    if (hierarchy.coarseCycleCount != 1U) {
        return 1.0;
    }
    return hierarchy.radialLayerCount <= 1U ? scalarVcycleTwoDimensionalOverrelaxation
                                            : scalarVcycleThreeDimensionalOverrelaxation;
}

void restrictScalarResidual(std::span<const double> fineResidual, bool hasCentralCore, std::uint32_t radialLayerCount,
                            const SphericalHierarchyTransfer& transfer, std::span<double> coarseRightHandSide,
                            core::WorkQueue* workQueue) {
    const std::size_t cellOffset = hasCentralCore ? 1U : 0U;
    if (hasCentralCore) {
        coarseRightHandSide[0] = fineResidual[0];
    }
    const auto& childOffsets = transfer.fineChildrenOffsetsByCoarseCell;
    const auto& fineChildren = transfer.fineChildrenByCoarseCell;
    const double* fineResidualData = fineResidual.data();
    double* coarseRightHandSideData = coarseRightHandSide.data();
    dispatchScalarColumns(
        transfer.coarseCellCount, radialLayerCount, workQueue,
        [&](std::size_t beginColumn, std::size_t endColumn) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            for (std::size_t coarseColumn = beginColumn; coarseColumn < endColumn; ++coarseColumn) {
                const std::size_t coarseBase = cellOffset + coarseColumn * radialLayerCount;
                const std::uint32_t childBegin = childOffsets[coarseColumn];
                const std::uint32_t childEnd = childOffsets[coarseColumn + 1U];
                std::size_t layer = 0U;
                for (; layer + laneCount <= radialLayerCount; layer += laneCount) {
                    auto sumVector = highway::Zero(doubleTag);
                    for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
                        const std::size_t fineBase =
                            cellOffset + static_cast<std::size_t>(fineChildren[slot]) * radialLayerCount;
                        sumVector =
                            highway::Add(sumVector, highway::LoadU(doubleTag, fineResidualData + fineBase + layer));
                    }
                    highway::StoreU(sumVector, doubleTag, coarseRightHandSideData + coarseBase + layer);
                }
                for (; layer < radialLayerCount; ++layer) {
                    double sum = 0.0;
                    for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
                        const std::size_t fineBase =
                            cellOffset + static_cast<std::size_t>(fineChildren[slot]) * radialLayerCount;
                        sum += fineResidualData[fineBase + layer];
                    }
                    coarseRightHandSideData[coarseBase + layer] = sum;
                }
            }
        });
}

void prolongAndAddScalarCorrection(std::span<const double> coarseCorrection, bool hasCentralCore,
                                   std::uint32_t radialLayerCount, double correctionScale,
                                   std::span<const std::uint32_t> parentCoarseColumns, std::span<double> fineSolution,
                                   core::WorkQueue* workQueue) {
    const std::size_t cellOffset = hasCentralCore ? 1U : 0U;
    if (hasCentralCore) {
        fineSolution[0] += correctionScale * coarseCorrection[0];
    }
    const double* coarseCorrectionData = coarseCorrection.data();
    double* fineSolutionData = fineSolution.data();
    dispatchScalarColumns(
        parentCoarseColumns.size(), radialLayerCount, workQueue,
        [&](std::size_t beginColumn, std::size_t endColumn) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto scaleVector = highway::Set(doubleTag, correctionScale);
            for (std::size_t fineColumn = beginColumn; fineColumn < endColumn; ++fineColumn) {
                const std::size_t fineBase = cellOffset + fineColumn * radialLayerCount;
                const std::size_t coarseBase =
                    cellOffset + static_cast<std::size_t>(parentCoarseColumns[fineColumn]) * radialLayerCount;
                std::size_t layer = 0U;
                for (; layer + laneCount <= radialLayerCount; layer += laneCount) {
                    const auto updated = highway::MulAdd(
                        scaleVector, highway::LoadU(doubleTag, coarseCorrectionData + coarseBase + layer),
                        highway::LoadU(doubleTag, fineSolutionData + fineBase + layer));
                    highway::StoreU(updated, doubleTag, fineSolutionData + fineBase + layer);
                }
                for (; layer < radialLayerCount; ++layer) {
                    fineSolutionData[fineBase + layer] += correctionScale * coarseCorrectionData[coarseBase + layer];
                }
            }
        });
}

[[nodiscard]] ScalarMatrixView viewCoarseScalarLevel(const ScalarMultigridLevel& level,
                                                     const ScalarMultigridHierarchy& hierarchy) noexcept {
    return ScalarMatrixView{
        .cellCount = level.cellCount,
        .columnCount = level.columnCount,
        .radialLayerCount = hierarchy.radialLayerCount,
        .hasCentralCore = hierarchy.hasCentralCore,
        .conductanceScale = 1.0,
        .diagonalEntries = level.diagonalEntries,
        .rowOffsets = level.rowOffsets,
        .neighborCells = level.neighborCells,
        .neighborConductances = level.neighborConductances,
    };
}

void runCoarseCycle(std::size_t coarseLevelIndex, const ScalarMultigridHierarchy& hierarchy,
                    std::span<const double> rightHandSide, std::span<double> solution,
                    ScalarMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& level = hierarchy.coarseLevels[coarseLevelIndex];
    const ScalarMatrixView matrix = viewCoarseScalarLevel(level, hierarchy);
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
    const std::size_t nextCoarseIndex = coarseLevelIndex - 1U;
    const auto& transfer = hierarchy.geometry->transfersToCoarser[nextCoarseIndex];
    auto& localResidual = workspace.coarseResiduals[coarseLevelIndex];
    auto& nextRightHandSide = workspace.coarseRightHandSides[nextCoarseIndex];
    auto& nextSolution = workspace.coarseSolutions[nextCoarseIndex];
    computeScalarResidual(matrix, rightHandSide, solution, localResidual, workQueue);
    restrictScalarResidual(localResidual, hierarchy.hasCentralCore, hierarchy.radialLayerCount, transfer,
                           nextRightHandSide, workQueue);
    std::ranges::fill(nextSolution, 0.0);
    const std::uint32_t repetitions =
        (nextCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseCycle(nextCoarseIndex, hierarchy, nextRightHandSide, nextSolution, workspace, workQueue);
    }
    prolongAndAddScalarCorrection(nextSolution, hierarchy.hasCentralCore, hierarchy.radialLayerCount,
                                  computeScalarCoarseCorrectionScale(hierarchy), transfer.parentCoarseCellByFineCell,
                                  solution, workQueue);
    applyScalarPostSmooth(matrix, level.inverseDiagonalEntries, rightHandSide, solution, workspace.smootherScratch,
                          workQueue);
}

} // namespace

void applyScalarMultigridPreconditioner(const ScalarMatrixView& finestMatrix, const ScalarMultigridHierarchy& hierarchy,
                                        std::span<const double> rightHandSide, std::span<double> solutionOut,
                                        ScalarMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    if (finestMatrix.cellCount == 0U) {
        return;
    }
    if (hierarchy.coarseLevels.empty()) {
        std::ranges::fill(solutionOut, 0.0);
        runScalarGaussSeidelSweep(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide, solutionOut,
                                  false);
        runScalarGaussSeidelSweep(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide, solutionOut,
                                  true);
        return;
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
    if (workspace.finestResidual.size() != finestMatrix.cellCount) {
        workspace.finestResidual.resize(finestMatrix.cellCount, 0.0);
    }
    if (finestMatrix.cellCount < parallelScalarSmoothingCellThreshold) {
        std::ranges::fill(solutionOut, 0.0);
    }

    applyScalarPreSmooth(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide, solutionOut,
                         workspace.smootherScratch, workQueue);
    const std::size_t topCoarseIndex = coarseCount - 1U;
    const auto& topTransfer = hierarchy.geometry->transfersToCoarser[topCoarseIndex];
    computeScalarResidual(finestMatrix, rightHandSide, solutionOut, workspace.finestResidual, workQueue);
    restrictScalarResidual(workspace.finestResidual, hierarchy.hasCentralCore, hierarchy.radialLayerCount, topTransfer,
                           workspace.coarseRightHandSides[topCoarseIndex], workQueue);
    std::ranges::fill(workspace.coarseSolutions[topCoarseIndex], 0.0);
    const std::uint32_t repetitions =
        (topCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseCycle(topCoarseIndex, hierarchy, workspace.coarseRightHandSides[topCoarseIndex],
                       workspace.coarseSolutions[topCoarseIndex], workspace, workQueue);
    }
    prolongAndAddScalarCorrection(workspace.coarseSolutions[topCoarseIndex], hierarchy.hasCentralCore,
                                  hierarchy.radialLayerCount, computeScalarCoarseCorrectionScale(hierarchy),
                                  topTransfer.parentCoarseCellByFineCell, solutionOut, workQueue);
    applyScalarPostSmooth(finestMatrix, hierarchy.finestInverseDiagonalEntries, rightHandSide, solutionOut,
                          workspace.smootherScratch, workQueue);
}

} // namespace derivean::simulation::sphericalMultigrid
