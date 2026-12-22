// Cohesive mixed-precision single-precision 2x2 tangent-block multigrid smoothers, fused
// residual+restriction+preSmooth, and fused postSmooth+unscale+CompensatedSum dot kernels (357 lines) using Google
// Highway SIMD (docs/credits.md): register-only pairwise lane reductions, L4+ adaptive parallelism, and bitwise 1T ==
// NT determinism.
#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

[[nodiscard]] constexpr std::size_t computeParallelBlockChunkSize(std::size_t cellCount) noexcept {
    if (cellCount >= 20000U) {
        return 2048U;
    }
    if (cellCount >= 8192U) {
        return 1024U;
    }
    return 256U;
}

template <typename Callback>
void dispatchBlockSmootherChunks(std::size_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkSize = computeParallelBlockChunkSize(cellCount);
    const std::size_t chunkCount = (cellCount + chunkSize - 1U) / chunkSize;
    if (workQueue != nullptr && cellCount >= parallelBlockSmoothingCellThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCell = chunkIndex * chunkSize;
            const std::size_t endCell = std::min(beginCell + chunkSize, cellCount);
            callback(chunkIndex, beginCell, endCell);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t beginCell = chunkIndex * chunkSize;
            const std::size_t endCell = std::min(beginCell + chunkSize, cellCount);
            callback(chunkIndex, beginCell, endCell);
        }
    }
}

void computeBlockRowProduct(std::size_t cell, const Block2x2Float* diagonals, const std::uint32_t* rowOffsets,
                            const std::uint32_t* neighbors, const Block2x2Float* offDiagonals,
                            const float* solutionData, float& productEastOut, float& productNorthOut) noexcept {
    const highway::FixedTag<float, 4> float4Tag;
    const highway::FixedTag<float, 2> float2Tag;
    const auto selfHalf = highway::LoadU(float2Tag, solutionData + cell * 2U);
    const auto selfVelocity = highway::Combine(float4Tag, selfHalf, selfHalf);
    auto accumulator = highway::Mul(highway::LoadU(float4Tag, diagonals[cell].data()), selfVelocity);

    const std::uint32_t begin = rowOffsets[cell];
    const std::uint32_t end = rowOffsets[cell + 1U];
    for (std::uint32_t slot = begin; slot < end; ++slot) {
        const auto neighborHalf =
            highway::LoadU(float2Tag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        const auto neighborVelocity = highway::Combine(float4Tag, neighborHalf, neighborHalf);
        accumulator =
            highway::MulAdd(highway::LoadU(float4Tag, offDiagonals[slot].data()), neighborVelocity, accumulator);
    }
    // Register-only pairwise lane sum: lane 0 = a0 + a1 (east), lane 2 = a2 + a3 (north), zero stack stall.
    const auto pairSummed = highway::Add(accumulator, highway::Reverse2(float4Tag, accumulator));
    productEastOut = highway::ExtractLane(pairSummed, 0);
    productNorthOut = highway::ExtractLane(pairSummed, 2);
}

void relaxBlockGaussSeidelCell(std::size_t cell, const std::uint32_t* rowOffsets, const std::uint32_t* neighbors,
                               const Block2x2Float* offDiagonals, const Block2x2Float* inverseDiagonals,
                               const float* rightHandSideData, float* solutionData) noexcept {
    const highway::FixedTag<float, 4> float4Tag;
    const highway::FixedTag<float, 2> float2Tag;
    auto offDiagonalAccumulator = highway::Zero(float4Tag);
    const std::uint32_t begin = rowOffsets[cell];
    const std::uint32_t end = rowOffsets[cell + 1U];
    for (std::uint32_t slot = begin; slot < end; ++slot) {
        const auto neighborHalf =
            highway::LoadU(float2Tag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        const auto neighborVelocity = highway::Combine(float4Tag, neighborHalf, neighborHalf);
        offDiagonalAccumulator = highway::MulAdd(highway::LoadU(float4Tag, offDiagonals[slot].data()), neighborVelocity,
                                                 offDiagonalAccumulator);
    }
    const auto pairSummed = highway::Add(offDiagonalAccumulator, highway::Reverse2(float4Tag, offDiagonalAccumulator));
    const float sumEast = rightHandSideData[cell * 2U] - highway::ExtractLane(pairSummed, 0);
    const float sumNorth = rightHandSideData[cell * 2U + 1U] - highway::ExtractLane(pairSummed, 2);
    const Block2x2Float& inverse = inverseDiagonals[cell];
    solutionData[cell * 2U] = inverse[0] * sumEast + inverse[1] * sumNorth;
    solutionData[cell * 2U + 1U] = inverse[2] * sumEast + inverse[3] * sumNorth;
}

inline void computeDampedBlockJacobiCellUpdate(std::size_t cell, const Block2x2Float* diagonals,
                                               const std::uint32_t* rowOffsets, const std::uint32_t* neighbors,
                                               const Block2x2Float* offDiagonals, const Block2x2Float* inverseDiagonals,
                                               const float* rightHandSideData, const float* solutionData,
                                               float dampingFactor, float& updatedEastOut,
                                               float& updatedNorthOut) noexcept {
    float productEast = 0.0F;
    float productNorth = 0.0F;
    computeBlockRowProduct(cell, diagonals, rowOffsets, neighbors, offDiagonals, solutionData, productEast,
                           productNorth);
    const float residualEast = rightHandSideData[cell * 2U] - productEast;
    const float residualNorth = rightHandSideData[cell * 2U + 1U] - productNorth;
    const Block2x2Float& inverse = inverseDiagonals[cell];
    updatedEastOut = solutionData[cell * 2U] + dampingFactor * (inverse[0] * residualEast + inverse[1] * residualNorth);
    updatedNorthOut =
        solutionData[cell * 2U + 1U] + dampingFactor * (inverse[2] * residualEast + inverse[3] * residualNorth);
}

template <typename WriteCellOutput>
void runFusedBlockPostSmoothPass(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                                 std::span<const float> currentSolution, float dampingFactor,
                                 core::WorkQueue* workQueue, WriteCellOutput&& writeCellOutput) {
    const auto* diagonals = matrix.diagonalBlocks.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    const auto* inverseDiagonals = matrix.inverseDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    const auto* solutionData = currentSolution.data();

    dispatchBlockSmootherChunks(
        matrix.cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                float updatedEast = 0.0F;
                float updatedNorth = 0.0F;
                computeDampedBlockJacobiCellUpdate(cell, diagonals, rowOffsets, neighbors, offDiagonals,
                                                   inverseDiagonals, rightHandSideData, solutionData, dampingFactor,
                                                   updatedEast, updatedNorth);
                writeCellOutput(chunkIndex, cell, updatedEast, updatedNorth);
            }
        });
}

} // namespace

void runBlockGaussSeidelSweep(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                              std::span<float> solution, bool reverse) noexcept {
    const std::size_t cellCount = matrix.cellCount;
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    const auto* inverseDiagonals = matrix.inverseDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    auto* solutionData = solution.data();

    if (reverse) {
        for (std::size_t cell = cellCount; cell-- > 0U;) {
            relaxBlockGaussSeidelCell(cell, rowOffsets, neighbors, offDiagonals, inverseDiagonals, rightHandSideData,
                                      solutionData);
        }
    } else {
        for (std::size_t cell = 0U; cell < cellCount; ++cell) {
            relaxBlockGaussSeidelCell(cell, rowOffsets, neighbors, offDiagonals, inverseDiagonals, rightHandSideData,
                                      solutionData);
        }
    }
}

void computeBlockResidual(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                          std::span<const float> solution, std::span<float> residualOut, core::WorkQueue* workQueue) {
    const auto* diagonals = matrix.diagonalBlocks.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    const auto* solutionData = solution.data();
    auto* residualData = residualOut.data();

    dispatchBlockSmootherChunks(matrix.cellCount, workQueue,
                                [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
                                    for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                                        float productEast = 0.0F;
                                        float productNorth = 0.0F;
                                        computeBlockRowProduct(cell, diagonals, rowOffsets, neighbors, offDiagonals,
                                                               solutionData, productEast, productNorth);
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
            float sumEast = 0.0F;
            float sumNorth = 0.0F;
            const std::uint32_t beginSlot = childOffsets[coarseCell];
            const std::uint32_t endSlot = childOffsets[coarseCell + 1U];
            for (std::uint32_t slot = beginSlot; slot < endSlot; ++slot) {
                const std::uint32_t fineCell = fineChildren[slot];
                float productEast = 0.0F;
                float productNorth = 0.0F;
                computeBlockRowProduct(fineCell, fineDiagonals, fineRowOffsets, fineNeighbors, fineOffDiagonals,
                                       fineSolutionData, productEast, productNorth);
                const float residualEast = fineRightHandSideData[static_cast<std::size_t>(fineCell) * 2U] - productEast;
                const float residualNorth =
                    fineRightHandSideData[static_cast<std::size_t>(fineCell) * 2U + 1U] - productNorth;
                const auto& rotation = rotations[fineCell];
                sumEast += rotation[0] * residualEast + rotation[2] * residualNorth;
                sumNorth += rotation[1] * residualEast + rotation[3] * residualNorth;
            }
            coarseRightHandSideData[coarseCell * 2U] = sumEast;
            coarseRightHandSideData[coarseCell * 2U + 1U] = sumNorth;
            if (applyParallelCoarsePreSmooth) {
                const Block2x2Float& inverse = coarseInverseDiagonals[coarseCell];
                coarseSolutionData[coarseCell * 2U] =
                    coarseDampingFactor * (inverse[0] * sumEast + inverse[1] * sumNorth);
                coarseSolutionData[coarseCell * 2U + 1U] =
                    coarseDampingFactor * (inverse[2] * sumEast + inverse[3] * sumNorth);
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

void applyBlockPreSmooth(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                         std::span<float> solution, core::WorkQueue* workQueue, float dampingFactor) {
    if (matrix.cellCount < parallelBlockSmoothingCellThreshold) {
        runBlockGaussSeidelSweep(matrix, rightHandSide, solution, false);
        return;
    }
    // Single symmetric damped block-Jacobi pre-sweep from zero initial guess: x_1 = omega * D^{-1} * b.
    const auto* inverseDiagonals = matrix.inverseDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    auto* solutionData = solution.data();
    dispatchBlockSmootherChunks(
        matrix.cellCount, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                const Block2x2Float& inverse = inverseDiagonals[cell];
                const float rightEast = rightHandSideData[cell * 2U];
                const float rightNorth = rightHandSideData[cell * 2U + 1U];
                solutionData[cell * 2U] = dampingFactor * (inverse[0] * rightEast + inverse[1] * rightNorth);
                solutionData[cell * 2U + 1U] = dampingFactor * (inverse[2] * rightEast + inverse[3] * rightNorth);
            }
        });
}

void applyBlockPostSmooth(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                          std::vector<float>& solutionInOut, std::vector<float>& scratchInOut,
                          core::WorkQueue* workQueue, float dampingFactor) {
    if (matrix.cellCount < parallelBlockSmoothingCellThreshold) {
        runBlockGaussSeidelSweep(matrix, rightHandSide, solutionInOut, true);
        return;
    }
    const std::size_t scalarSize = static_cast<std::size_t>(matrix.cellCount) * 2U;
    scratchInOut.resize(scalarSize);
    float* scratchData = scratchInOut.data();
    runFusedBlockPostSmoothPass(
        matrix, rightHandSide, solutionInOut, dampingFactor, workQueue,
        [scratchData](std::size_t, std::size_t cell, float updatedEast, float updatedNorth) noexcept {
            scratchData[cell * 2U] = updatedEast;
            scratchData[cell * 2U + 1U] = updatedNorth;
        });
    solutionInOut.swap(scratchInOut);
}

void applyBlockPostSmoothAndUnscaleToDouble(const ScaledFloatTangentBlockMatrix& matrix,
                                            std::span<const float> rightHandSide,
                                            std::span<const float> currentSolution, double outputScale,
                                            std::span<double> solutionOut, core::WorkQueue* workQueue,
                                            float dampingFactor, std::span<const double> residualForInnerProduct,
                                            std::vector<double>* chunkInnerProductSumsOut) {
    double* destination = solutionOut.data();
    if (chunkInnerProductSumsOut != nullptr &&
        residualForInnerProduct.size() == static_cast<std::size_t>(matrix.cellCount) * 2U) {
        const std::size_t chunkSize = computeParallelBlockChunkSize(matrix.cellCount);
        const std::size_t chunkCount = (static_cast<std::size_t>(matrix.cellCount) + chunkSize - 1U) / chunkSize;
        chunkInnerProductSumsOut->resize(chunkCount);
        const auto* diagonals = matrix.diagonalBlocks.data();
        const auto* rowOffsets = matrix.rowOffsets.data();
        const auto* neighbors = matrix.neighborCells.data();
        const auto* offDiagonals = matrix.offDiagonalBlocks.data();
        const auto* inverseDiagonals = matrix.inverseDiagonalBlocks.data();
        const auto* rightHandSideData = rightHandSide.data();
        const auto* solutionData = currentSolution.data();
        const double* residualData = residualForInnerProduct.data();
        double* chunkSumsData = chunkInnerProductSumsOut->data();

        dispatchBlockSmootherChunks(
            matrix.cellCount, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
                world::CompensatedSum localInnerProduct{};
                for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                    float updatedEast = 0.0F;
                    float updatedNorth = 0.0F;
                    computeDampedBlockJacobiCellUpdate(cell, diagonals, rowOffsets, neighbors, offDiagonals,
                                                       inverseDiagonals, rightHandSideData, solutionData, dampingFactor,
                                                       updatedEast, updatedNorth);
                    const double doubleEast = outputScale * static_cast<double>(updatedEast);
                    const double doubleNorth = outputScale * static_cast<double>(updatedNorth);
                    destination[cell * 2U] = doubleEast;
                    destination[cell * 2U + 1U] = doubleNorth;
                    world::accumulate(localInnerProduct, residualData[cell * 2U] * doubleEast +
                                                             residualData[cell * 2U + 1U] * doubleNorth);
                }
                chunkSumsData[chunkIndex] = world::combined(localInnerProduct);
            });
        return;
    }

    runFusedBlockPostSmoothPass(
        matrix, rightHandSide, currentSolution, dampingFactor, workQueue,
        [destination, outputScale](std::size_t, std::size_t cell, float updatedEast, float updatedNorth) noexcept {
            destination[cell * 2U] = outputScale * static_cast<double>(updatedEast);
            destination[cell * 2U + 1U] = outputScale * static_cast<double>(updatedNorth);
        });
}

} // namespace derivean::simulation::sphericalMultigrid
