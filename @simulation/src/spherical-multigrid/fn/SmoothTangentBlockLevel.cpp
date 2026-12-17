// Double-precision 2x2 tangent-block multigrid smoothers and residual kernels using Google Highway SIMD
// (docs/credits.md, Google Highway) with fused single-pass post-smoothing and exact rigid-rotation nullspace accuracy.
#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <cstring>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

constexpr std::size_t parallelBlockSmootherChunkSize = 2048U;
// For 3-node triangle FEM, spectral radius rho(D^{-1} A) <= 3; omega = 0.55 < 2/3 guarantees strictly SPD smoothing.
constexpr double blockJacobiDampingFactor = 0.55;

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

void computeBlockRowProduct(std::size_t cell, const Block2x2* diagonals, const std::size_t* rowOffsets,
                            const std::uint32_t* neighbors, const Block2x2* offDiagonals, const double* solutionData,
                            double& productEastOut, double& productNorthOut) noexcept {
    const highway::FixedTag<double, 2> doublePairTag;
    const auto selfVelocity = highway::LoadU(doublePairTag, solutionData + cell * 2U);
    const Block2x2& diagonal = diagonals[cell];
    auto accumulatorRow0 = highway::Mul(highway::LoadU(doublePairTag, diagonal.data()), selfVelocity);
    auto accumulatorRow1 = highway::Mul(highway::LoadU(doublePairTag, diagonal.data() + 2U), selfVelocity);

    const std::size_t begin = rowOffsets[cell];
    const std::size_t end = rowOffsets[cell + 1U];
    for (std::size_t slot = begin; slot < end; ++slot) {
        const auto neighborVelocity =
            highway::LoadU(doublePairTag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        const Block2x2& block = offDiagonals[slot];
        accumulatorRow0 =
            highway::MulAdd(highway::LoadU(doublePairTag, block.data()), neighborVelocity, accumulatorRow0);
        accumulatorRow1 =
            highway::MulAdd(highway::LoadU(doublePairTag, block.data() + 2U), neighborVelocity, accumulatorRow1);
    }
    productEastOut = highway::ReduceSum(doublePairTag, accumulatorRow0);
    productNorthOut = highway::ReduceSum(doublePairTag, accumulatorRow1);
}

void relaxBlockGaussSeidelCell(std::size_t cell, const std::size_t* rowOffsets, const std::uint32_t* neighbors,
                               const Block2x2* offDiagonals, const Block2x2* inverseDiagonals,
                               const double* rightHandSideData, double* solutionData) noexcept {
    const highway::FixedTag<double, 2> doublePairTag;
    auto offDiagonalRow0 = highway::Zero(doublePairTag);
    auto offDiagonalRow1 = highway::Zero(doublePairTag);
    const std::size_t begin = rowOffsets[cell];
    const std::size_t end = rowOffsets[cell + 1U];
    for (std::size_t slot = begin; slot < end; ++slot) {
        const auto neighborVelocity =
            highway::LoadU(doublePairTag, solutionData + static_cast<std::size_t>(neighbors[slot]) * 2U);
        const Block2x2& block = offDiagonals[slot];
        offDiagonalRow0 =
            highway::MulAdd(highway::LoadU(doublePairTag, block.data()), neighborVelocity, offDiagonalRow0);
        offDiagonalRow1 =
            highway::MulAdd(highway::LoadU(doublePairTag, block.data() + 2U), neighborVelocity, offDiagonalRow1);
    }
    const double sumEast = rightHandSideData[cell * 2U] - highway::ReduceSum(doublePairTag, offDiagonalRow0);
    const double sumNorth = rightHandSideData[cell * 2U + 1U] - highway::ReduceSum(doublePairTag, offDiagonalRow1);
    const Block2x2& inverse = inverseDiagonals[cell];
    solutionData[cell * 2U] = inverse[0] * sumEast + inverse[1] * sumNorth;
    solutionData[cell * 2U + 1U] = inverse[2] * sumEast + inverse[3] * sumNorth;
}

} // namespace

void runBlockGaussSeidelSweep(const TangentBlockMatrixView& matrix, std::span<const Block2x2> inverseDiagonalBlocks,
                              std::span<const double> rightHandSide, std::span<double> solution,
                              bool reverse) noexcept {
    const std::size_t cellCount = matrix.cellCount;
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    const auto* inverseDiagonals = inverseDiagonalBlocks.data();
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

void computeBlockResidual(const TangentBlockMatrixView& matrix, std::span<const double> rightHandSide,
                          std::span<const double> solution, std::span<double> residualOut, core::WorkQueue* workQueue) {
    const auto* diagonals = matrix.diagonalBlocks.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    const auto* solutionData = solution.data();
    auto* residualData = residualOut.data();

    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cell = beginCell; cell < endCell; ++cell) {
            double productEast = 0.0;
            double productNorth = 0.0;
            computeBlockRowProduct(cell, diagonals, rowOffsets, neighbors, offDiagonals, solutionData, productEast,
                                   productNorth);
            residualData[cell * 2U] = rightHandSideData[cell * 2U] - productEast;
            residualData[cell * 2U + 1U] = rightHandSideData[cell * 2U + 1U] - productNorth;
        }
    });
}

void applyBlockPreSmooth(const TangentBlockMatrixView& matrix, std::span<const Block2x2> inverseDiagonalBlocks,
                         std::span<const double> rightHandSide, std::span<double> solution,
                         std::vector<double>& /*scratch*/, core::WorkQueue* workQueue) {
    if (matrix.cellCount < parallelBlockSmoothingCellThreshold) {
        runBlockGaussSeidelSweep(matrix, inverseDiagonalBlocks, rightHandSide, solution, false);
        return;
    }
    // Single symmetric damped block-Jacobi pre-sweep from zero initial guess: x_1 = omega * D^{-1} * b.
    const auto* inverseDiagonals = inverseDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    auto* solutionData = solution.data();
    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cell = beginCell; cell < endCell; ++cell) {
            const Block2x2& inverse = inverseDiagonals[cell];
            const double rightEast = rightHandSideData[cell * 2U];
            const double rightNorth = rightHandSideData[cell * 2U + 1U];
            solutionData[cell * 2U] = blockJacobiDampingFactor * (inverse[0] * rightEast + inverse[1] * rightNorth);
            solutionData[cell * 2U + 1U] =
                blockJacobiDampingFactor * (inverse[2] * rightEast + inverse[3] * rightNorth);
        }
    });
}

void applyBlockPostSmooth(const TangentBlockMatrixView& matrix, std::span<const Block2x2> inverseDiagonalBlocks,
                          std::span<const double> rightHandSide, std::span<double> solution,
                          std::vector<double>& scratch, core::WorkQueue* workQueue) {
    if (matrix.cellCount < parallelBlockSmoothingCellThreshold) {
        runBlockGaussSeidelSweep(matrix, inverseDiagonalBlocks, rightHandSide, solution, true);
        return;
    }
    const std::size_t scalarSize = static_cast<std::size_t>(matrix.cellCount) * 2U;
    if (scratch.size() < scalarSize) {
        scratch.resize(scalarSize, 0.0);
    }
    const auto* diagonals = matrix.diagonalBlocks.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    const auto* inverseDiagonals = inverseDiagonalBlocks.data();
    const auto* rightHandSideData = rightHandSide.data();
    auto* solutionData = solution.data();
    auto* scratchData = scratch.data();

    // Fused single-pass residual + damped block-Jacobi update into scratch, eliminating residualScratch write+read.
    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cell = beginCell; cell < endCell; ++cell) {
            double productEast = 0.0;
            double productNorth = 0.0;
            computeBlockRowProduct(cell, diagonals, rowOffsets, neighbors, offDiagonals, solutionData, productEast,
                                   productNorth);
            const double residualEast = rightHandSideData[cell * 2U] - productEast;
            const double residualNorth = rightHandSideData[cell * 2U + 1U] - productNorth;
            const Block2x2& inverse = inverseDiagonals[cell];
            scratchData[cell * 2U] = solutionData[cell * 2U] + blockJacobiDampingFactor * (inverse[0] * residualEast +
                                                                                           inverse[1] * residualNorth);
            scratchData[cell * 2U + 1U] =
                solutionData[cell * 2U + 1U] +
                blockJacobiDampingFactor * (inverse[2] * residualEast + inverse[3] * residualNorth);
        }
    });
    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        std::memcpy(solutionData + beginCell * 2U, scratchData + beginCell * 2U,
                    (endCell - beginCell) * 2U * sizeof(double));
    });
}

} // namespace derivean::simulation::sphericalMultigrid
