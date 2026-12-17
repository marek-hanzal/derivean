// Mixed-precision single-precision 2x2 tangent-block multigrid smoothers and residual kernels using Google Highway
// SIMD (docs/credits.md, Google Highway): loads each 2x2 block in one 128-bit vector and eliminates post-smooth copies.
#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

constexpr std::size_t parallelBlockSmootherChunkSize = 2048U;
// For 3-node triangle FEM, spectral radius rho(D^{-1} A) <= 3; omega = 0.55 < 2/3 guarantees strictly SPD smoothing.
constexpr float blockJacobiDampingFactor = 0.55F;

template <typename Callback>
void dispatchBlockSmootherCells(std::size_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && cellCount >= parallelBlockSmoothingCellThreshold) {
        const std::size_t chunkCount =
            (cellCount + parallelBlockSmootherChunkSize - 1U) / parallelBlockSmootherChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCell = chunkIndex * parallelBlockSmootherChunkSize;
            const std::size_t endCell = std::min(beginCell + parallelBlockSmootherChunkSize, cellCount);
            callback(beginCell, endCell);
        });
    } else {
        callback(0U, cellCount);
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
    alignas(16) std::array<float, 4> lanes{};
    highway::Store(accumulator, float4Tag, lanes.data());
    productEastOut = lanes[0] + lanes[1];
    productNorthOut = lanes[2] + lanes[3];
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
    alignas(16) std::array<float, 4> lanes{};
    highway::Store(offDiagonalAccumulator, float4Tag, lanes.data());
    const float sumEast = rightHandSideData[cell * 2U] - (lanes[0] + lanes[1]);
    const float sumNorth = rightHandSideData[cell * 2U + 1U] - (lanes[2] + lanes[3]);
    const Block2x2Float& inverse = inverseDiagonals[cell];
    solutionData[cell * 2U] = inverse[0] * sumEast + inverse[1] * sumNorth;
    solutionData[cell * 2U + 1U] = inverse[2] * sumEast + inverse[3] * sumNorth;
}

template <typename WriteCellOutput>
void runFusedBlockPostSmoothPass(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                                 std::span<const float> currentSolution, core::WorkQueue* workQueue,
                                 WriteCellOutput&& writeCellOutput) {
    const auto* diagonals = matrix.diagonalBlocks.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    const auto* inverseDiagonals = matrix.inverseDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    const auto* solutionData = currentSolution.data();

    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cell = beginCell; cell < endCell; ++cell) {
            float productEast = 0.0F;
            float productNorth = 0.0F;
            computeBlockRowProduct(cell, diagonals, rowOffsets, neighbors, offDiagonals, solutionData, productEast,
                                   productNorth);
            const float residualEast = rightHandSideData[cell * 2U] - productEast;
            const float residualNorth = rightHandSideData[cell * 2U + 1U] - productNorth;
            const Block2x2Float& inverse = inverseDiagonals[cell];
            const float updatedEast = solutionData[cell * 2U] + blockJacobiDampingFactor * (inverse[0] * residualEast +
                                                                                            inverse[1] * residualNorth);
            const float updatedNorth =
                solutionData[cell * 2U + 1U] +
                blockJacobiDampingFactor * (inverse[2] * residualEast + inverse[3] * residualNorth);
            writeCellOutput(cell, updatedEast, updatedNorth);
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

    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cell = beginCell; cell < endCell; ++cell) {
            float productEast = 0.0F;
            float productNorth = 0.0F;
            computeBlockRowProduct(cell, diagonals, rowOffsets, neighbors, offDiagonals, solutionData, productEast,
                                   productNorth);
            residualData[cell * 2U] = rightHandSideData[cell * 2U] - productEast;
            residualData[cell * 2U + 1U] = rightHandSideData[cell * 2U + 1U] - productNorth;
        }
    });
}

void applyBlockPreSmooth(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                         std::span<float> solution, core::WorkQueue* workQueue) {
    if (matrix.cellCount < parallelBlockSmoothingCellThreshold) {
        runBlockGaussSeidelSweep(matrix, rightHandSide, solution, false);
        return;
    }
    // Single symmetric damped block-Jacobi pre-sweep from zero initial guess: x_1 = omega * D^{-1} * b.
    const auto* inverseDiagonals = matrix.inverseDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    auto* solutionData = solution.data();
    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cell = beginCell; cell < endCell; ++cell) {
            const Block2x2Float& inverse = inverseDiagonals[cell];
            const float rightEast = rightHandSideData[cell * 2U];
            const float rightNorth = rightHandSideData[cell * 2U + 1U];
            solutionData[cell * 2U] = blockJacobiDampingFactor * (inverse[0] * rightEast + inverse[1] * rightNorth);
            solutionData[cell * 2U + 1U] =
                blockJacobiDampingFactor * (inverse[2] * rightEast + inverse[3] * rightNorth);
        }
    });
}

void applyBlockPostSmooth(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                          std::vector<float>& solutionInOut, std::vector<float>& scratchInOut,
                          core::WorkQueue* workQueue) {
    if (matrix.cellCount < parallelBlockSmoothingCellThreshold) {
        runBlockGaussSeidelSweep(matrix, rightHandSide, solutionInOut, true);
        return;
    }
    const std::size_t scalarSize = static_cast<std::size_t>(matrix.cellCount) * 2U;
    scratchInOut.resize(scalarSize);
    float* scratchData = scratchInOut.data();
    runFusedBlockPostSmoothPass(matrix, rightHandSide, solutionInOut, workQueue,
                                [scratchData](std::size_t cell, float updatedEast, float updatedNorth) noexcept {
                                    scratchData[cell * 2U] = updatedEast;
                                    scratchData[cell * 2U + 1U] = updatedNorth;
                                });
    solutionInOut.swap(scratchInOut);
}

void applyBlockPostSmoothAndUnscaleToDouble(const ScaledFloatTangentBlockMatrix& matrix,
                                            std::span<const float> rightHandSide,
                                            std::span<const float> currentSolution, double outputScale,
                                            std::span<double> solutionOut, core::WorkQueue* workQueue) {
    double* destination = solutionOut.data();
    runFusedBlockPostSmoothPass(
        matrix, rightHandSide, currentSolution, workQueue,
        [destination, outputScale](std::size_t cell, float updatedEast, float updatedNorth) noexcept {
            destination[cell * 2U] = outputScale * static_cast<double>(updatedEast);
            destination[cell * 2U + 1U] = outputScale * static_cast<double>(updatedNorth);
        });
}

} // namespace derivean::simulation::sphericalMultigrid
