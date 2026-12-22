#pragma once

#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::sphericalMultigrid::detail {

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
inline void dispatchBlockSmootherChunks(std::size_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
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

inline void computeBlockRowProduct(std::size_t cell, const Block2x2Float* diagonals, const std::uint32_t* rowOffsets,
                                   const std::uint32_t* neighbors, const Block2x2Float* offDiagonals,
                                   const float* solutionData, float& productEastOut, float& productNorthOut) noexcept {
    const hwy::HWY_NAMESPACE::FixedTag<float, 4> float4Tag;
    const hwy::HWY_NAMESPACE::FixedTag<float, 2> float2Tag;
    const auto selfHalf = hwy::HWY_NAMESPACE::LoadU(float2Tag, solutionData + cell * 2U);
    const auto selfVelocity = hwy::HWY_NAMESPACE::Combine(float4Tag, selfHalf, selfHalf);
    auto accumulator =
        hwy::HWY_NAMESPACE::Mul(hwy::HWY_NAMESPACE::LoadU(float4Tag, diagonals[cell].data()), selfVelocity);

    const std::uint32_t begin = rowOffsets[cell];
    const std::uint32_t end = rowOffsets[cell + 1U];
    for (std::uint32_t slot = begin; slot < end; ++slot) {
        const auto neighborHalf =
            hwy::HWY_NAMESPACE::LoadU(float2Tag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        const auto neighborVelocity = hwy::HWY_NAMESPACE::Combine(float4Tag, neighborHalf, neighborHalf);
        accumulator = hwy::HWY_NAMESPACE::MulAdd(hwy::HWY_NAMESPACE::LoadU(float4Tag, offDiagonals[slot].data()),
                                                 neighborVelocity, accumulator);
    }
    // Register-only pairwise lane sum: lane 0 = a0 + a1 (east), lane 2 = a2 + a3 (north), zero stack stall.
    const auto pairSummed = hwy::HWY_NAMESPACE::Add(accumulator, hwy::HWY_NAMESPACE::Reverse2(float4Tag, accumulator));
    productEastOut = hwy::HWY_NAMESPACE::ExtractLane(pairSummed, 0);
    productNorthOut = hwy::HWY_NAMESPACE::ExtractLane(pairSummed, 2);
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
inline void runFusedBlockPostSmoothPass(const ScaledFloatTangentBlockMatrix& matrix,
                                        std::span<const float> rightHandSide, std::span<const float> currentSolution,
                                        float dampingFactor, core::WorkQueue* workQueue,
                                        WriteCellOutput&& writeCellOutput) {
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

} // namespace derivean::simulation::sphericalMultigrid::detail
