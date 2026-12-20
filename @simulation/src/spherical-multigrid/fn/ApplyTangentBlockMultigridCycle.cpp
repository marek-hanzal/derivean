// Cohesive mixed-precision 2x2 tangent-block multigrid V/W-cycle preconditioner (~270 lines): power-of-two scales
// right-hand sides into single precision, fuses residual + SO(2)-rotated restriction + coarse pre-smooth per level,
// applies float32 SO(2) prolongation, and fuses finest post-smooth + unscale + optional CompensatedSum dot to double.
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include "matter/fn/MaterialTotals.hpp"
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
        const std::size_t chunkSize =
            (cellCount >= 20000U) ? parallelBlockChunkSize : ((cellCount >= 8192U) ? 1024U : 256U);
        const std::size_t chunkCount = (cellCount + chunkSize - 1U) / chunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCell = chunkIndex * chunkSize;
            const std::size_t endCell = std::min(beginCell + chunkSize, cellCount);
            callback(beginCell, endCell);
        });
    } else {
        callback(0U, cellCount);
    }
}

void prolongAndAddBlockCorrection(std::span<const float> coarseCorrection, const SphericalHierarchyTransfer& transfer,
                                  std::span<float> fineSolution, core::WorkQueue* workQueue) {
    const auto* parentCells = transfer.parentCoarseCellByFineCell.data();
    const auto* rotations = transfer.coarseToFineTangentRotationsFloat.data();
    const float* coarseData = coarseCorrection.data();
    float* fineData = fineSolution.data();
    dispatchBlockCells(transfer.fineCellCount, workQueue, [&](std::size_t beginFine, std::size_t endFine) noexcept {
        for (std::size_t fineCell = beginFine; fineCell < endFine; ++fineCell) {
            const std::size_t coarseBase = static_cast<std::size_t>(parentCells[fineCell]) * 2U;
            const float coarseEast = coarseData[coarseBase];
            const float coarseNorth = coarseData[coarseBase + 1U];
            const auto& rotation = rotations[fineCell];
            fineData[fineCell * 2U] +=
                coarseCorrectionOverrelaxation * (rotation[0] * coarseEast + rotation[1] * coarseNorth);
            fineData[fineCell * 2U + 1U] +=
                coarseCorrectionOverrelaxation * (rotation[2] * coarseEast + rotation[3] * coarseNorth);
        }
    });
}

void runCoarseBlockCycle(std::size_t coarseLevelIndex, const TangentBlockMultigridHierarchy& hierarchy,
                         std::span<const float> rightHandSide, std::vector<float>& solutionInOut,
                         bool preSmoothedByParent, TangentBlockMultigridWorkspace& workspace,
                         core::WorkQueue* workQueue) {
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

    const float dampingFactor = hierarchy.smootherDampingFactor;
    if (!preSmoothedByParent) {
        applyBlockPreSmooth(level, rightHandSide, solutionInOut, workQueue, dampingFactor);
    }
    const std::size_t nextCoarseIndex = coarseLevelIndex - 1U;
    const auto& nextLevel = hierarchy.coarseLevels[nextCoarseIndex];
    const auto& transfer = hierarchy.geometry->transfersToCoarser[nextCoarseIndex];
    auto& nextRightHandSide = workspace.coarseRightHandSides[nextCoarseIndex];
    auto& nextSolution = workspace.coarseSolutions[nextCoarseIndex];

    const std::uint32_t repetitions =
        (nextCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    const bool fuseChildPreSmooth =
        (nextCoarseIndex > 0U) && (repetitions == 1U) && (nextLevel.cellCount >= parallelBlockSmoothingCellThreshold);
    computeResidualRestrictAndPreSmooth(level, rightHandSide, solutionInOut, transfer, nextLevel, nextRightHandSide,
                                        nextSolution, fuseChildPreSmooth, dampingFactor, workQueue);
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseBlockCycle(nextCoarseIndex, hierarchy, nextRightHandSide, nextSolution,
                            fuseChildPreSmooth && (cycle == 0U), workspace, workQueue);
    }
    prolongAndAddBlockCorrection(nextSolution, transfer, solutionInOut, workQueue);
    applyBlockPostSmooth(level, rightHandSide, solutionInOut, workspace.smootherScratch, workQueue, dampingFactor);
}

void accumulateSerialInnerProduct(std::span<const double> residualForInnerProduct, std::span<const double> solutionOut,
                                  std::vector<double>* chunkInnerProductSumsOut) noexcept {
    if (chunkInnerProductSumsOut == nullptr || residualForInnerProduct.size() != solutionOut.size()) {
        return;
    }
    world::CompensatedSum total{};
    for (std::size_t index = 0U; index < solutionOut.size(); ++index) {
        world::accumulate(total, residualForInnerProduct[index] * solutionOut[index]);
    }
    chunkInnerProductSumsOut->assign(1U, world::combined(total));
}

} // namespace

void applyTangentBlockMultigridPreconditioner(const TangentBlockMatrixView& finestMatrix,
                                              const TangentBlockMultigridHierarchy& hierarchy,
                                              std::span<const double> rightHandSide, std::span<double> solutionOut,
                                              TangentBlockMultigridWorkspace& workspace, core::WorkQueue* workQueue,
                                              double precomputedMaximumAbsoluteRightHandSide,
                                              std::span<const double> residualForInnerProduct,
                                              std::vector<double>* chunkInnerProductSumsOut) {
    if (finestMatrix.cellCount == 0U || hierarchy.finestLevel.cellCount != finestMatrix.cellCount) {
        return;
    }
    const std::size_t finestScalars = static_cast<std::size_t>(finestMatrix.cellCount) * 2U;

    // Power-of-two scaling of the right-hand side guarantees full 24-bit float dynamic range without overflow or
    // underflow regardless of physical force magnitudes, and max-reduction is strictly 1T == NT bitwise identical.
    double maximumAbsoluteRightHandSide = precomputedMaximumAbsoluteRightHandSide;
    if (!(maximumAbsoluteRightHandSide > 0.0) || !std::isfinite(maximumAbsoluteRightHandSide)) {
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
        if (workQueue != nullptr && finestMatrix.cellCount >= parallelBlockSmoothingCellThreshold &&
            scaleChunks >= 2U) {
            workQueue->runBatch(scaleChunks, findMaximumChunk);
        } else {
            for (std::size_t chunkIndex = 0U; chunkIndex < scaleChunks; ++chunkIndex) {
                findMaximumChunk(chunkIndex);
            }
        }
        maximumAbsoluteRightHandSide = 0.0;
        for (const double value : workspace.scaleChunkMaxima) {
            maximumAbsoluteRightHandSide = std::max(maximumAbsoluteRightHandSide, value);
        }
    }
    if (!(maximumAbsoluteRightHandSide > 0.0) || !std::isfinite(maximumAbsoluteRightHandSide)) {
        std::ranges::fill(solutionOut, 0.0);
        if (chunkInnerProductSumsOut != nullptr) {
            chunkInnerProductSumsOut->assign(1U, 0.0);
        }
        return;
    }
    int rightHandSideExponent = 0;
    (void)std::frexp(maximumAbsoluteRightHandSide, &rightHandSideExponent);
    const double inverseRightHandSideScale = std::ldexp(1.0, -rightHandSideExponent);
    const double outputScale = std::ldexp(1.0, rightHandSideExponent) * hierarchy.inverseMatrixScale;
    const float dampingFactor = hierarchy.smootherDampingFactor;

    workspace.finestRightHandSide.resize(finestScalars);
    workspace.finestSolution.resize(finestScalars);
    const bool useParallelFinest = finestMatrix.cellCount >= parallelBlockSmoothingCellThreshold;

    // Fused right-hand-side demotion + finest pre-smooth in one WorkQueue barrier when parallel.
    if (useParallelFinest) {
        const auto* inverseDiagonals = hierarchy.finestLevel.inverseDiagonalBlocks.data();
        const double* rightHandSideDoubleData = rightHandSide.data();
        float* rightHandSideFloatData = workspace.finestRightHandSide.data();
        float* finestSolutionData = workspace.finestSolution.data();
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
        accumulateSerialInnerProduct(residualForInnerProduct, solutionOut, chunkInnerProductSumsOut);
        return;
    }

    const std::size_t coarseCount = hierarchy.coarseLevels.size();
    if (workspace.coarseRightHandSides.size() != coarseCount) {
        workspace.coarseRightHandSides.resize(coarseCount);
        workspace.coarseSolutions.resize(coarseCount);
        for (std::size_t level = 0U; level < coarseCount; ++level) {
            const std::size_t scalarSize = static_cast<std::size_t>(hierarchy.coarseLevels[level].cellCount) * 2U;
            workspace.coarseRightHandSides[level].resize(scalarSize, 0.0F);
            workspace.coarseSolutions[level].resize(scalarSize, 0.0F);
        }
    }

    if (!useParallelFinest) {
        applyBlockPreSmooth(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution, workQueue,
                            dampingFactor);
    }
    const std::size_t topCoarseIndex = coarseCount - 1U;
    const auto& topCoarseLevel = hierarchy.coarseLevels[topCoarseIndex];
    const auto& topTransfer = hierarchy.geometry->transfersToCoarser[topCoarseIndex];
    const std::uint32_t repetitions =
        (topCoarseIndex == 0U && hierarchy.hasCoarsestCholesky) ? 1U : hierarchy.coarseCycleCount;
    const bool fuseTopCoarsePreSmooth = (topCoarseIndex > 0U) && (repetitions == 1U) &&
                                        (topCoarseLevel.cellCount >= parallelBlockSmoothingCellThreshold);
    computeResidualRestrictAndPreSmooth(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution,
                                        topTransfer, topCoarseLevel, workspace.coarseRightHandSides[topCoarseIndex],
                                        workspace.coarseSolutions[topCoarseIndex], fuseTopCoarsePreSmooth,
                                        dampingFactor, workQueue);
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        runCoarseBlockCycle(topCoarseIndex, hierarchy, workspace.coarseRightHandSides[topCoarseIndex],
                            workspace.coarseSolutions[topCoarseIndex], fuseTopCoarsePreSmooth && (cycle == 0U),
                            workspace, workQueue);
    }
    prolongAndAddBlockCorrection(workspace.coarseSolutions[topCoarseIndex], topTransfer, workspace.finestSolution,
                                 workQueue);
    if (useParallelFinest) {
        applyBlockPostSmoothAndUnscaleToDouble(hierarchy.finestLevel, workspace.finestRightHandSide,
                                               workspace.finestSolution, outputScale, solutionOut, workQueue,
                                               dampingFactor, residualForInnerProduct, chunkInnerProductSumsOut);
    } else {
        runBlockGaussSeidelSweep(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution, true);
        for (std::size_t index = 0U; index < finestScalars; ++index) {
            solutionOut[index] = outputScale * static_cast<double>(workspace.finestSolution[index]);
        }
        accumulateSerialInnerProduct(residualForInnerProduct, solutionOut, chunkInnerProductSumsOut);
    }
}

} // namespace derivean::simulation::sphericalMultigrid
