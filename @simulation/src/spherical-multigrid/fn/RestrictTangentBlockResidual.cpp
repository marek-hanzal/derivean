#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"

#include "spherical-multigrid/fn/SmoothTangentBlockLevelInternal.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid {

void computeBlockResidual(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                          std::span<const float> solution, std::span<float> residualOut, core::WorkQueue* workQueue) {
    const auto* diagonals = matrix.diagonalBlocks.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    const auto* solutionData = solution.data();
    auto* residualData = residualOut.data();

    detail::dispatchBlockSmootherChunks(
        matrix.cellCount, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                float productEast = 0.0F;
                float productNorth = 0.0F;
                detail::computeBlockRowProduct(cell, diagonals, rowOffsets, neighbors, offDiagonals, solutionData,
                                               productEast, productNorth);
                residualData[cell * 2U] = rightHandSideData[cell * 2U] - productEast;
                residualData[cell * 2U + 1U] = rightHandSideData[cell * 2U + 1U] - productNorth;
            }
        });
}

void computeResidualRestrictAndPreSmooth(const ScaledFloatTangentBlockMatrix& fineMatrix,
                                         std::span<const float> fineRightHandSide, std::span<const float> fineSolution,
                                         const SphericalHierarchyTransfer& transfer,
                                         const ScaledFloatTangentBlockMatrix& coarseMatrix,
                                         std::span<float> coarseRightHandSideOut, std::span<float> coarseSolutionOut,
                                         bool applyParallelCoarsePreSmooth, float coarseDampingFactor,
                                         core::WorkQueue* workQueue) {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 2> floatPairTag;

    const auto* fineDiagonals = fineMatrix.diagonalBlocks.data();
    const auto* fineRowOffsets = fineMatrix.rowOffsets.data();
    const auto* fineNeighbors = fineMatrix.neighborCells.data();
    const auto* fineOffDiagonals = fineMatrix.offDiagonalBlocks.data();
    const auto* fineRightHandSideData = fineRightHandSide.data();
    const auto* fineSolutionData = fineSolution.data();
    const auto* childOffsets = transfer.fineChildrenOffsetsByCoarseCell.data();
    const auto* fineChildren = transfer.fineChildrenByCoarseCell.data();
    const auto* rotations = transfer.coarseToFineTangentRotationsFloat.data();
    const auto* coarseInverseDiagonals = coarseMatrix.inverseDiagonalBlocks.data();
    float* coarseRightHandSideData = coarseRightHandSideOut.data();
    float* coarseSolutionData = coarseSolutionOut.data();

    const std::size_t coarseCount = transfer.coarseCellCount;
    const std::size_t dispatchWorkCells = transfer.fineCellCount;
    const std::size_t coarseChunkSize =
        (coarseCount >= 8192U)
            ? 1024U
            : ((coarseCount >= 2048U)
                   ? 256U
                   : ((dispatchWorkCells >= parallelBlockSmoothingCellThreshold) ? 64U : coarseCount));
    const std::size_t chunkCount =
        (coarseChunkSize > 0U) ? ((coarseCount + coarseChunkSize - 1U) / coarseChunkSize) : 0U;

    const auto processCoarseRange = [&](std::size_t beginCoarse, std::size_t endCoarse) noexcept {
        for (std::size_t coarseCell = beginCoarse; coarseCell < endCoarse; ++coarseCell) {
            auto sumPair = highway::Zero(floatPairTag);
            const std::uint32_t beginSlot = childOffsets[coarseCell];
            const std::uint32_t endSlot = childOffsets[coarseCell + 1U];
            for (std::uint32_t slot = beginSlot; slot < endSlot; ++slot) {
                const std::uint32_t fineCell = fineChildren[slot];
                float productEast = 0.0F;
                float productNorth = 0.0F;
                detail::computeBlockRowProduct(fineCell, fineDiagonals, fineRowOffsets, fineNeighbors, fineOffDiagonals,
                                               fineSolutionData, productEast, productNorth);
                const float residualEast = fineRightHandSideData[static_cast<std::size_t>(fineCell) * 2U] - productEast;
                const float residualNorth =
                    fineRightHandSideData[static_cast<std::size_t>(fineCell) * 2U + 1U] - productNorth;
                const auto& rotation = rotations[fineCell];
                sumPair = highway::MulAdd(highway::LoadU(floatPairTag, rotation.data() + 0U),
                                          highway::Set(floatPairTag, residualEast), sumPair);
                sumPair = highway::MulAdd(highway::LoadU(floatPairTag, rotation.data() + 2U),
                                          highway::Set(floatPairTag, residualNorth), sumPair);
            }
            float sumTerms[2] = {};
            highway::StoreU(sumPair, floatPairTag, sumTerms);
            coarseRightHandSideData[coarseCell * 2U] = sumTerms[0];
            coarseRightHandSideData[coarseCell * 2U + 1U] = sumTerms[1];
            if (applyParallelCoarsePreSmooth) {
                detail::multiplyBlock2x2FloatPair(coarseInverseDiagonals[coarseCell], sumTerms[0], sumTerms[1],
                                                  coarseDampingFactor, coarseSolutionData[coarseCell * 2U],
                                                  coarseSolutionData[coarseCell * 2U + 1U]);
            } else {
                coarseSolutionData[coarseCell * 2U] = 0.0F;
                coarseSolutionData[coarseCell * 2U + 1U] = 0.0F;
            }
        }
    };

    if (workQueue != nullptr && dispatchWorkCells >= parallelBlockSmoothingCellThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCoarse = chunkIndex * coarseChunkSize;
            const std::size_t endCoarse = std::min(beginCoarse + coarseChunkSize, coarseCount);
            processCoarseRange(beginCoarse, endCoarse);
        });
    } else {
        processCoarseRange(0U, coarseCount);
    }
}

} // namespace derivean::simulation::sphericalMultigrid
