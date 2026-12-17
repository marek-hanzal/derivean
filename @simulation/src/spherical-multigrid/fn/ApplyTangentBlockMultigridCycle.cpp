// Cohesive mixed-precision 2x2 tangent-block multigrid V/W-cycle preconditioner (258 lines): power-of-two scales
// right-hand sides into single precision, applies SO(2)-rotated restriction/prolongation, and unscales directly to
// double.
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

constexpr std::size_t parallelBlockChunkSize = 2048U;
// Piecewise-constant aggregation Galerkin coarsening (P0^T A P0) overestimates smooth-mode energy by ~2x per level
// (Notay 2010, Theorem 2.1); scaling the coarse correction by 1.8 cancels per-level energy inflation while keeping
// the symmetric two-grid preconditioner (2S - SAS) + alpha (I - SA) P M_c P^T (I - AS) strictly SPD for all alpha > 0.
constexpr float coarseCorrectionOverrelaxation = 1.8F;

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

void restrictBlockResidual(std::span<const float> fineResidual, const SphericalHierarchyTransfer& transfer,
                           std::span<float> coarseRightHandSide, core::WorkQueue* workQueue) {
    const auto& childOffsets = transfer.fineChildrenOffsetsByCoarseCell;
    const auto& fineChildren = transfer.fineChildrenByCoarseCell;
    dispatchBlockCells(
        transfer.coarseCellCount, workQueue, [&](std::size_t beginCoarse, std::size_t endCoarse) noexcept {
            for (std::size_t coarseCell = beginCoarse; coarseCell < endCoarse; ++coarseCell) {
                float sumEast = 0.0F;
                float sumNorth = 0.0F;
                const std::uint32_t beginSlot = childOffsets[coarseCell];
                const std::uint32_t endSlot = childOffsets[coarseCell + 1U];
                for (std::uint32_t slot = beginSlot; slot < endSlot; ++slot) {
                    const std::uint32_t fineCell = fineChildren[slot];
                    const float residualEast = fineResidual[static_cast<std::size_t>(fineCell) * 2U];
                    const float residualNorth = fineResidual[static_cast<std::size_t>(fineCell) * 2U + 1U];
                    const Block2x2& rotation = transfer.coarseToFineTangentRotations[fineCell];
                    sumEast += static_cast<float>(rotation[0]) * residualEast +
                               static_cast<float>(rotation[2]) * residualNorth;
                    sumNorth += static_cast<float>(rotation[1]) * residualEast +
                                static_cast<float>(rotation[3]) * residualNorth;
                }
                coarseRightHandSide[coarseCell * 2U] = sumEast;
                coarseRightHandSide[coarseCell * 2U + 1U] = sumNorth;
            }
        });
}

void prolongAndAddBlockCorrection(std::span<const float> coarseCorrection, const SphericalHierarchyTransfer& transfer,
                                  std::span<float> fineSolution, core::WorkQueue* workQueue) {
    dispatchBlockCells(transfer.fineCellCount, workQueue, [&](std::size_t beginFine, std::size_t endFine) noexcept {
        for (std::size_t fineCell = beginFine; fineCell < endFine; ++fineCell) {
            const std::size_t coarseBase = static_cast<std::size_t>(transfer.parentCoarseCellByFineCell[fineCell]) * 2U;
            const float coarseEast = coarseCorrection[coarseBase];
            const float coarseNorth = coarseCorrection[coarseBase + 1U];
            const Block2x2& rotation = transfer.coarseToFineTangentRotations[fineCell];
            fineSolution[fineCell * 2U] +=
                coarseCorrectionOverrelaxation *
                (static_cast<float>(rotation[0]) * coarseEast + static_cast<float>(rotation[1]) * coarseNorth);
            fineSolution[fineCell * 2U + 1U] +=
                coarseCorrectionOverrelaxation *
                (static_cast<float>(rotation[2]) * coarseEast + static_cast<float>(rotation[3]) * coarseNorth);
        }
    });
}

void runCoarseBlockCycle(std::size_t coarseLevelIndex, const TangentBlockMultigridHierarchy& hierarchy,
                         std::span<const float> rightHandSide, std::vector<float>& solutionInOut,
                         TangentBlockMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& level = hierarchy.coarseLevels[coarseLevelIndex];
    if (coarseLevelIndex == 0U) {
        if (hierarchy.hasCoarsestCholesky) {
            const std::size_t scalarSize = rightHandSide.size();
            workspace.coarsestRightHandSideDouble.resize(scalarSize);
            workspace.coarsestSolutionDouble.resize(scalarSize);
            for (std::size_t index = 0U; index < scalarSize; ++index) {
                workspace.coarsestRightHandSideDouble[index] = static_cast<double>(rightHandSide[index]);
            }
            solveDenseCholesky(hierarchy.coarsestCholesky, workspace.coarsestRightHandSideDouble,
                               workspace.coarsestSolutionDouble);
            const double matrixScale = hierarchy.matrixScale;
            for (std::size_t index = 0U; index < scalarSize; ++index) {
                solutionInOut[index] = static_cast<float>(matrixScale * workspace.coarsestSolutionDouble[index]);
            }
            return;
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            runBlockGaussSeidelSweep(level, rightHandSide, solutionInOut, false);
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            runBlockGaussSeidelSweep(level, rightHandSide, solutionInOut, true);
        }
        return;
    }

    applyBlockPreSmooth(level, rightHandSide, solutionInOut, workQueue);
    const std::size_t nextCoarseIndex = coarseLevelIndex - 1U;
    const auto& transfer = hierarchy.geometry->transfersToCoarser[nextCoarseIndex];
    auto& localResidual = workspace.coarseResiduals[coarseLevelIndex];
    auto& nextRightHandSide = workspace.coarseRightHandSides[nextCoarseIndex];
    auto& nextSolution = workspace.coarseSolutions[nextCoarseIndex];

    computeBlockResidual(level, rightHandSide, solutionInOut, localResidual, workQueue);
    restrictBlockResidual(localResidual, transfer, nextRightHandSide, workQueue);
    std::ranges::fill(nextSolution, 0.0F);
    const std::uint32_t repetitions =
        (nextCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseBlockCycle(nextCoarseIndex, hierarchy, nextRightHandSide, nextSolution, workspace, workQueue);
    }
    prolongAndAddBlockCorrection(nextSolution, transfer, solutionInOut, workQueue);
    applyBlockPostSmooth(level, rightHandSide, solutionInOut, workspace.smootherScratch, workQueue);
}

} // namespace

void applyTangentBlockMultigridPreconditioner(const TangentBlockMatrixView& finestMatrix,
                                              const TangentBlockMultigridHierarchy& hierarchy,
                                              std::span<const double> rightHandSide, std::span<double> solutionOut,
                                              TangentBlockMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    if (finestMatrix.cellCount == 0U || hierarchy.finestLevel.cellCount != finestMatrix.cellCount) {
        return;
    }
    const std::size_t finestScalars = static_cast<std::size_t>(finestMatrix.cellCount) * 2U;

    // Power-of-two scaling of the right-hand side guarantees full 24-bit float dynamic range without overflow or
    // underflow regardless of physical force magnitudes, and max-reduction is strictly 1T == NT bitwise identical.
    constexpr std::size_t scaleChunkSize = 4096U;
    const std::size_t scaleChunks = (finestScalars + scaleChunkSize - 1U) / scaleChunkSize;
    workspace.scaleChunkMaxima.resize(scaleChunks);
    const auto findMaximumChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t begin = chunkIndex * scaleChunkSize;
        const std::size_t end = std::min(begin + scaleChunkSize, finestScalars);
        double localMaximum = 0.0;
        for (std::size_t index = begin; index < end; ++index) {
            localMaximum = std::max(localMaximum, std::abs(rightHandSide[index]));
        }
        workspace.scaleChunkMaxima[chunkIndex] = localMaximum;
    };
    if (workQueue != nullptr && finestMatrix.cellCount >= parallelBlockSmoothingCellThreshold && scaleChunks >= 2U) {
        workQueue->runBatch(scaleChunks, findMaximumChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < scaleChunks; ++chunkIndex) {
            findMaximumChunk(chunkIndex);
        }
    }
    double maximumAbsoluteRightHandSide = 0.0;
    for (const double value : workspace.scaleChunkMaxima) {
        maximumAbsoluteRightHandSide = std::max(maximumAbsoluteRightHandSide, value);
    }
    if (!(maximumAbsoluteRightHandSide > 0.0) || !std::isfinite(maximumAbsoluteRightHandSide)) {
        std::ranges::fill(solutionOut, 0.0);
        return;
    }
    int rightHandSideExponent = 0;
    (void)std::frexp(maximumAbsoluteRightHandSide, &rightHandSideExponent);
    const double inverseRightHandSideScale = std::ldexp(1.0, -rightHandSideExponent);
    const double outputScale = std::ldexp(1.0, rightHandSideExponent) * hierarchy.inverseMatrixScale;

    workspace.finestRightHandSide.resize(finestScalars);
    workspace.finestSolution.resize(finestScalars);
    const bool useParallelFinest = finestMatrix.cellCount >= parallelBlockSmoothingCellThreshold;

    // Fused right-hand-side demotion + finest pre-smooth in one WorkQueue barrier when parallel.
    if (useParallelFinest) {
        const auto* inverseDiagonals = hierarchy.finestLevel.inverseDiagonalBlocks.data();
        const double* rightHandSideDoubleData = rightHandSide.data();
        float* rightHandSideFloatData = workspace.finestRightHandSide.data();
        float* finestSolutionData = workspace.finestSolution.data();
        constexpr float dampingFactor = 0.55F;
        dispatchBlockCells(finestMatrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                const float rightEast =
                    static_cast<float>(rightHandSideDoubleData[cell * 2U] * inverseRightHandSideScale);
                const float rightNorth =
                    static_cast<float>(rightHandSideDoubleData[cell * 2U + 1U] * inverseRightHandSideScale);
                rightHandSideFloatData[cell * 2U] = rightEast;
                rightHandSideFloatData[cell * 2U + 1U] = rightNorth;
                const Block2x2Float& inverse = inverseDiagonals[cell];
                finestSolutionData[cell * 2U] = dampingFactor * (inverse[0] * rightEast + inverse[1] * rightNorth);
                finestSolutionData[cell * 2U + 1U] = dampingFactor * (inverse[2] * rightEast + inverse[3] * rightNorth);
            }
        });
    } else {
        for (std::size_t index = 0U; index < finestScalars; ++index) {
            workspace.finestRightHandSide[index] = static_cast<float>(rightHandSide[index] * inverseRightHandSideScale);
            workspace.finestSolution[index] = 0.0F;
        }
    }

    if (hierarchy.coarseLevels.empty()) {
        runBlockGaussSeidelSweep(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution, false);
        runBlockGaussSeidelSweep(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution, true);
        for (std::size_t index = 0U; index < finestScalars; ++index) {
            solutionOut[index] = outputScale * static_cast<double>(workspace.finestSolution[index]);
        }
        return;
    }

    const std::size_t coarseCount = hierarchy.coarseLevels.size();
    if (workspace.coarseRightHandSides.size() != coarseCount) {
        workspace.coarseRightHandSides.resize(coarseCount);
        workspace.coarseSolutions.resize(coarseCount);
        workspace.coarseResiduals.resize(coarseCount);
        for (std::size_t level = 0U; level < coarseCount; ++level) {
            const std::size_t scalarSize = static_cast<std::size_t>(hierarchy.coarseLevels[level].cellCount) * 2U;
            workspace.coarseRightHandSides[level].resize(scalarSize, 0.0F);
            workspace.coarseSolutions[level].resize(scalarSize, 0.0F);
            workspace.coarseResiduals[level].resize(scalarSize, 0.0F);
        }
    }
    workspace.finestResidual.resize(finestScalars);

    if (!useParallelFinest) {
        applyBlockPreSmooth(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution, workQueue);
    }
    const std::size_t topCoarseIndex = coarseCount - 1U;
    const auto& topTransfer = hierarchy.geometry->transfersToCoarser[topCoarseIndex];
    computeBlockResidual(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution,
                         workspace.finestResidual, workQueue);
    restrictBlockResidual(workspace.finestResidual, topTransfer, workspace.coarseRightHandSides[topCoarseIndex],
                          workQueue);
    std::ranges::fill(workspace.coarseSolutions[topCoarseIndex], 0.0F);
    const std::uint32_t repetitions =
        (topCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseBlockCycle(topCoarseIndex, hierarchy, workspace.coarseRightHandSides[topCoarseIndex],
                            workspace.coarseSolutions[topCoarseIndex], workspace, workQueue);
    }
    prolongAndAddBlockCorrection(workspace.coarseSolutions[topCoarseIndex], topTransfer, workspace.finestSolution,
                                 workQueue);
    if (useParallelFinest) {
        applyBlockPostSmoothAndUnscaleToDouble(hierarchy.finestLevel, workspace.finestRightHandSide,
                                               workspace.finestSolution, outputScale, solutionOut, workQueue);
    } else {
        runBlockGaussSeidelSweep(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution, true);
        for (std::size_t index = 0U; index < finestScalars; ++index) {
            solutionOut[index] = outputScale * static_cast<double>(workspace.finestSolution[index]);
        }
    }
}

} // namespace derivean::simulation::sphericalMultigrid
