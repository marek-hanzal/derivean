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

inline void multiplyBlock2x2FloatPair(const Block2x2Float& block, float inputEast, float inputNorth, float scale,
                                      float& outputEastOut, float& outputNorthOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 4> floatQuadTag;
    const highway::Half<decltype(floatQuadTag)> floatPairTag;
    const float inputValues[2] = {inputEast, inputNorth};
    const auto inputPair = highway::LoadU(floatPairTag, inputValues);
    const auto productQuad =
        highway::Mul(highway::LoadU(floatQuadTag, block.data()), highway::Combine(floatQuadTag, inputPair, inputPair));
    alignas(16) float terms[4] = {};
    highway::StoreU(productQuad, floatQuadTag, terms);
    outputEastOut = scale * (terms[0] + terms[1]);
    outputNorthOut = scale * (terms[2] + terms[3]);
}

inline void computeBlockRowProduct(std::size_t cell, const Block2x2Float* diagonals, const std::uint32_t* rowOffsets,
                                   const std::uint32_t* neighbors, const Block2x2Float* offDiagonals,
                                   const float* solutionData, float& productEastOut, float& productNorthOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 4> floatQuadTag;
    const highway::Half<decltype(floatQuadTag)> floatPairTag;

    const auto selfPair = highway::LoadU(floatPairTag, solutionData + cell * 2U);
    auto accumulatorEven = highway::Mul(highway::LoadU(floatQuadTag, diagonals[cell].data()),
                                        highway::Combine(floatQuadTag, selfPair, selfPair));
    auto accumulatorOdd = highway::Zero(floatQuadTag);

    const std::uint32_t begin = rowOffsets[cell];
    const std::uint32_t end = rowOffsets[cell + 1U];
    std::uint32_t slot = begin;
    for (; slot + 2U <= end; slot += 2U) {
        const auto neighborEvenPair =
            highway::LoadU(floatPairTag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        const auto neighborOddPair =
            highway::LoadU(floatPairTag, solutionData + static_cast<std::size_t>(neighbors[slot + 1U]) * 2U);
        accumulatorEven =
            highway::MulAdd(highway::LoadU(floatQuadTag, offDiagonals[slot].data()),
                            highway::Combine(floatQuadTag, neighborEvenPair, neighborEvenPair), accumulatorEven);
        accumulatorOdd =
            highway::MulAdd(highway::LoadU(floatQuadTag, offDiagonals[slot + 1U].data()),
                            highway::Combine(floatQuadTag, neighborOddPair, neighborOddPair), accumulatorOdd);
    }
    for (; slot < end; ++slot) {
        const auto neighborPair =
            highway::LoadU(floatPairTag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        accumulatorEven = highway::MulAdd(highway::LoadU(floatQuadTag, offDiagonals[slot].data()),
                                          highway::Combine(floatQuadTag, neighborPair, neighborPair), accumulatorEven);
    }

    alignas(16) float terms[4] = {};
    highway::StoreU(highway::Add(accumulatorEven, accumulatorOdd), floatQuadTag, terms);
    productEastOut = terms[0] + terms[1];
    productNorthOut = terms[2] + terms[3];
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
    float deltaEast = 0.0F;
    float deltaNorth = 0.0F;
    multiplyBlock2x2FloatPair(inverseDiagonals[cell], residualEast, residualNorth, dampingFactor, deltaEast,
                              deltaNorth);
    updatedEastOut = solutionData[cell * 2U] + deltaEast;
    updatedNorthOut = solutionData[cell * 2U + 1U] + deltaNorth;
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
