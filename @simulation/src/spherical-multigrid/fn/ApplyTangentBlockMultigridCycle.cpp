#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"
#include "spherical-multigrid/fn/SmoothTangentBlockLevelInternal.hpp"
#include "spherical-multigrid/fn/TangentBlockMultigridCycleInternal.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid {

void applyTangentBlockMultigridPreconditioner(const TangentBlockMatrixView& finestMatrix,
                                              const TangentBlockMultigridHierarchy& hierarchy,
                                              std::span<const double> rightHandSide, std::span<double> solutionOut,
                                              TangentBlockMultigridWorkspace& workspace, core::WorkQueue* workQueue,
                                              double precomputedMaximumAbsoluteRightHandSide,
                                              std::span<const double> residualForInnerProduct,
                                              std::vector<double>* chunkInnerProductSumsOut) {
    namespace highway = hwy::HWY_NAMESPACE;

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
        const double* rightHandSidePointer = rightHandSide.data();
        const auto findMaximumChunk = [&](std::size_t chunkIndex) noexcept {
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const std::size_t begin = chunkIndex * scaleChunkSize;
            const std::size_t end = std::min(begin + scaleChunkSize, finestScalars);
            auto maximumVector = highway::Zero(doubleTag);
            std::size_t index = begin;
            for (; index + laneCount <= end; index += laneCount) {
                maximumVector =
                    highway::Max(maximumVector, highway::Abs(highway::LoadU(doubleTag, rightHandSidePointer + index)));
            }
            double localMaximum = highway::ReduceMax(doubleTag, maximumVector);
            for (; index < end; ++index) {
                localMaximum = std::max(localMaximum, std::abs(rightHandSidePointer[index]));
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
    // Damped block-Jacobi on L4+ (2048+ cells) eliminates the finest pre-smooth SpMV and fuses post-smooth, double
    // unscaling, and inner-product accumulation in one pass, while WorkQueue dispatch remains gated at 4096+ cells.
    constexpr std::uint32_t dampedJacobiFinestCellThreshold = 2048U;
    const bool useDampedJacobiFinest =
        !hierarchy.coarseLevels.empty() && (finestMatrix.cellCount >= dampedJacobiFinestCellThreshold);

    // Fused right-hand-side demotion + finest pre-smooth in one pass (serial on L4, parallel on L5+).
    if (useDampedJacobiFinest) {
        const auto* inverseDiagonals = hierarchy.finestLevel.inverseDiagonalBlocks.data();
        const double* rightHandSideDoubleData = rightHandSide.data();
        float* rightHandSideFloatData = workspace.finestRightHandSide.data();
        float* finestSolutionData = workspace.finestSolution.data();
        detail::dispatchBlockCells(
            finestMatrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                    const float rightEast =
                        static_cast<float>(rightHandSideDoubleData[cell * 2U] * inverseRightHandSideScale);
                    const float rightNorth =
                        static_cast<float>(rightHandSideDoubleData[cell * 2U + 1U] * inverseRightHandSideScale);
                    rightHandSideFloatData[cell * 2U] = rightEast;
                    rightHandSideFloatData[cell * 2U + 1U] = rightNorth;
                    detail::multiplyBlock2x2FloatPair(inverseDiagonals[cell], rightEast, rightNorth, dampingFactor,
                                                      finestSolutionData[cell * 2U],
                                                      finestSolutionData[cell * 2U + 1U]);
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
        detail::accumulateSerialInnerProduct(residualForInnerProduct, solutionOut, chunkInnerProductSumsOut);
        return;
    }

    const std::size_t coarseCount = hierarchy.coarseLevels.size();
    if (workspace.coarseRightHandSides.size() != coarseCount) {
        workspace.coarseRightHandSides.resize(coarseCount);
        workspace.coarseSolutions.resize(coarseCount);
    }
    for (std::size_t level = 0U; level < coarseCount; ++level) {
        const std::size_t scalarSize = static_cast<std::size_t>(hierarchy.coarseLevels[level].cellCount) * 2U;
        if (workspace.coarseRightHandSides[level].size() != scalarSize) {
            workspace.coarseRightHandSides[level].resize(scalarSize, 0.0F);
            workspace.coarseSolutions[level].resize(scalarSize, 0.0F);
        }
    }

    if (!useDampedJacobiFinest) {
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
        detail::runCoarseBlockCycle(topCoarseIndex, hierarchy, workspace.coarseRightHandSides[topCoarseIndex],
                                    workspace.coarseSolutions[topCoarseIndex], fuseTopCoarsePreSmooth && (cycle == 0U),
                                    workspace, workQueue);
    }
    detail::prolongAndAddBlockCorrection(workspace.coarseSolutions[topCoarseIndex], topTransfer,
                                         workspace.finestSolution, workQueue);
    if (useDampedJacobiFinest) {
        applyBlockPostSmoothAndUnscaleToDouble(hierarchy.finestLevel, workspace.finestRightHandSide,
                                               workspace.finestSolution, outputScale, solutionOut, workQueue,
                                               dampingFactor, residualForInnerProduct, chunkInnerProductSumsOut);
    } else {
        runBlockGaussSeidelSweep(hierarchy.finestLevel, workspace.finestRightHandSide, workspace.finestSolution, true);
        for (std::size_t index = 0U; index < finestScalars; ++index) {
            solutionOut[index] = outputScale * static_cast<double>(workspace.finestSolution[index]);
        }
        detail::accumulateSerialInnerProduct(residualForInnerProduct, solutionOut, chunkInnerProductSumsOut);
    }
}

} // namespace derivean::simulation::sphericalMultigrid
