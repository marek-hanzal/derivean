#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/SmoothTangentBlockLevelInternal.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid {
namespace {

void relaxBlockGaussSeidelCell(std::size_t cell, const std::uint32_t* rowOffsets, const std::uint32_t* neighbors,
                               const Block2x2Float* offDiagonals, const Block2x2Float* inverseDiagonals,
                               const float* rightHandSideData, float* solutionData) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 4> floatQuadTag;
    const highway::Half<decltype(floatQuadTag)> floatPairTag;

    auto offDiagonalEven = highway::Zero(floatQuadTag);
    auto offDiagonalOdd = highway::Zero(floatQuadTag);
    const std::uint32_t begin = rowOffsets[cell];
    const std::uint32_t end = rowOffsets[cell + 1U];
    std::uint32_t slot = begin;
    for (; slot + 2U <= end; slot += 2U) {
        const auto neighborEvenPair =
            highway::LoadU(floatPairTag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        const auto neighborOddPair =
            highway::LoadU(floatPairTag, solutionData + static_cast<std::size_t>(neighbors[slot + 1U]) * 2U);
        offDiagonalEven =
            highway::MulAdd(highway::LoadU(floatQuadTag, offDiagonals[slot].data()),
                            highway::Combine(floatQuadTag, neighborEvenPair, neighborEvenPair), offDiagonalEven);
        offDiagonalOdd =
            highway::MulAdd(highway::LoadU(floatQuadTag, offDiagonals[slot + 1U].data()),
                            highway::Combine(floatQuadTag, neighborOddPair, neighborOddPair), offDiagonalOdd);
    }
    for (; slot < end; ++slot) {
        const auto neighborPair =
            highway::LoadU(floatPairTag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        offDiagonalEven = highway::MulAdd(highway::LoadU(floatQuadTag, offDiagonals[slot].data()),
                                          highway::Combine(floatQuadTag, neighborPair, neighborPair), offDiagonalEven);
    }

    alignas(16) float offDiagonalTerms[4] = {};
    highway::StoreU(highway::Add(offDiagonalEven, offDiagonalOdd), floatQuadTag, offDiagonalTerms);
    const float sumEast = rightHandSideData[cell * 2U] - (offDiagonalTerms[0] + offDiagonalTerms[1]);
    const float sumNorth = rightHandSideData[cell * 2U + 1U] - (offDiagonalTerms[2] + offDiagonalTerms[3]);
    detail::multiplyBlock2x2FloatPair(inverseDiagonals[cell], sumEast, sumNorth, 1.0F, solutionData[cell * 2U],
                                      solutionData[cell * 2U + 1U]);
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
                detail::multiplyBlock2x2FloatPair(inverseDiagonals[cell], rightHandSideData[cell * 2U],
                                                  rightHandSideData[cell * 2U + 1U], dampingFactor,
                                                  solutionData[cell * 2U], solutionData[cell * 2U + 1U]);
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
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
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
                const auto scaleVector = highway::Set(doublePairTag, outputScale);
                auto sumPair = highway::Zero(doublePairTag);
                auto errorPair = highway::Zero(doublePairTag);
                for (std::size_t cell = beginCell; cell < endCell; ++cell) {
                    float updatedEast = 0.0F;
                    float updatedNorth = 0.0F;
                    detail::computeDampedBlockJacobiCellUpdate(cell, diagonals, rowOffsets, neighbors, offDiagonals,
                                                               inverseDiagonals, rightHandSideData, solutionData,
                                                               dampingFactor, updatedEast, updatedNorth);
                    const double promoted[2] = {static_cast<double>(updatedEast), static_cast<double>(updatedNorth)};
                    const auto scaledPair = highway::Mul(scaleVector, highway::LoadU(doublePairTag, promoted));
                    highway::StoreU(scaledPair, doublePairTag, destination + cell * 2U);
                    const auto productPair =
                        highway::Mul(highway::LoadU(doublePairTag, residualData + cell * 2U), scaledPair);
                    const auto nextSum = highway::Add(sumPair, productPair);
                    const auto virtualAmount = highway::Sub(nextSum, sumPair);
                    const auto sumRounding = highway::Sub(sumPair, highway::Sub(nextSum, virtualAmount));
                    const auto amountRounding = highway::Sub(productPair, virtualAmount);
                    errorPair = highway::Add(errorPair, highway::Add(sumRounding, amountRounding));
                    sumPair = nextSum;
                }
                alignas(16) double sums[2] = {};
                alignas(16) double errors[2] = {};
                highway::StoreU(sumPair, doublePairTag, sums);
                highway::StoreU(errorPair, doublePairTag, errors);
                world::CompensatedSum localInnerProduct{};
                world::accumulate(localInnerProduct, sums[0]);
                world::accumulate(localInnerProduct, sums[1]);
                world::accumulate(localInnerProduct, errors[0]);
                world::accumulate(localInnerProduct, errors[1]);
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
