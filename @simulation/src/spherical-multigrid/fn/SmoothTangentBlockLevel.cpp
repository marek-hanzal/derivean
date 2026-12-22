#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/SmoothTangentBlockLevelInternal.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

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
    detail::dispatchBlockSmootherChunks(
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
    detail::runFusedBlockPostSmoothPass(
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
        const std::size_t chunkSize = detail::computeParallelBlockChunkSize(matrix.cellCount);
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

        detail::dispatchBlockSmootherChunks(
            matrix.cellCount, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
                world::CompensatedSum localInnerProduct{};
                for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                    float updatedEast = 0.0F;
                    float updatedNorth = 0.0F;
                    detail::computeDampedBlockJacobiCellUpdate(cell, diagonals, rowOffsets, neighbors, offDiagonals,
                                                               inverseDiagonals, rightHandSideData, solutionData,
                                                               dampingFactor, updatedEast, updatedNorth);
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

    detail::runFusedBlockPostSmoothPass(
        matrix, rightHandSide, currentSolution, dampingFactor, workQueue,
        [destination, outputScale](std::size_t, std::size_t cell, float updatedEast, float updatedNorth) noexcept {
            destination[cell * 2U] = outputScale * static_cast<double>(updatedEast);
            destination[cell * 2U + 1U] = outputScale * static_cast<double>(updatedNorth);
        });
}

} // namespace derivean::simulation::sphericalMultigrid
