#include "spherical-multigrid/fn/SmoothTangentBlockLevel.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {

constexpr std::size_t parallelBlockSmootherChunkSize = 16384U;
// For 3-node triangle FEM, spectral radius rho(D^{-1} A) <= 3; omega = 0.55 < 2/3 guarantees strictly SPD smoothing.
constexpr double blockJacobiDampingFactor = 0.55;

template <typename Callback>
void dispatchBlockSmootherCells(std::size_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && cellCount >= 2U * parallelBlockSmootherChunkSize) {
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

void relaxBlockGaussSeidelCell(std::size_t cell, const std::size_t* rowOffsets, const std::uint32_t* neighbors,
                               const Block2x2* offDiagonals, const Block2x2* inverseDiagonals,
                               const double* rightHandSideData, double* solutionData) noexcept {
    double sumEast = rightHandSideData[cell * 2U];
    double sumNorth = rightHandSideData[cell * 2U + 1U];
    const std::size_t begin = rowOffsets[cell];
    const std::size_t end = rowOffsets[cell + 1U];
    for (std::size_t slot = begin; slot < end; ++slot) {
        const std::size_t neighborBase = static_cast<std::size_t>(neighbors[slot]) * 2U;
        const double neighborEast = solutionData[neighborBase];
        const double neighborNorth = solutionData[neighborBase + 1U];
        const Block2x2& block = offDiagonals[slot];
        sumEast -= block[0] * neighborEast + block[1] * neighborNorth;
        sumNorth -= block[2] * neighborEast + block[3] * neighborNorth;
    }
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
            const double cellEast = solutionData[cell * 2U];
            const double cellNorth = solutionData[cell * 2U + 1U];
            const Block2x2& diagonal = diagonals[cell];
            double productEast = diagonal[0] * cellEast + diagonal[1] * cellNorth;
            double productNorth = diagonal[2] * cellEast + diagonal[3] * cellNorth;
            const std::size_t begin = rowOffsets[cell];
            const std::size_t end = rowOffsets[cell + 1U];
            for (std::size_t slot = begin; slot < end; ++slot) {
                const std::size_t neighborBase = static_cast<std::size_t>(neighbors[slot]) * 2U;
                const double neighborEast = solutionData[neighborBase];
                const double neighborNorth = solutionData[neighborBase + 1U];
                const Block2x2& block = offDiagonals[slot];
                productEast += block[0] * neighborEast + block[1] * neighborNorth;
                productNorth += block[2] * neighborEast + block[3] * neighborNorth;
            }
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
    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cell = beginCell; cell < endCell; ++cell) {
            const Block2x2& inverse = inverseDiagonalBlocks[cell];
            const double rightEast = rightHandSide[cell * 2U];
            const double rightNorth = rightHandSide[cell * 2U + 1U];
            solution[cell * 2U] = blockJacobiDampingFactor * (inverse[0] * rightEast + inverse[1] * rightNorth);
            solution[cell * 2U + 1U] = blockJacobiDampingFactor * (inverse[2] * rightEast + inverse[3] * rightNorth);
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
    const std::span<double> residualScratch{scratch.data(), scalarSize};
    // Matching single symmetric damped block-Jacobi post-sweep: combined operator is strictly SPD for omega < 2/3.
    computeBlockResidual(matrix, rightHandSide, solution, residualScratch, workQueue);
    dispatchBlockSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cell = beginCell; cell < endCell; ++cell) {
            const Block2x2& inverse = inverseDiagonalBlocks[cell];
            const double residualEast = residualScratch[cell * 2U];
            const double residualNorth = residualScratch[cell * 2U + 1U];
            solution[cell * 2U] += blockJacobiDampingFactor * (inverse[0] * residualEast + inverse[1] * residualNorth);
            solution[cell * 2U + 1U] +=
                blockJacobiDampingFactor * (inverse[2] * residualEast + inverse[3] * residualNorth);
        }
    });
}

} // namespace derivean::simulation::sphericalMultigrid
