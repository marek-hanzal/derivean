#include "spherical-multigrid/fn/SmoothScalarMultigridLevel.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {

constexpr std::size_t parallelScalarSmootherChunkSize = 1024U;
// For SPD M-matrices with non-negative off-diagonal conductances, rho(D^{-1} A) <= 2; omega = 0.67 is strictly SPD.
constexpr double scalarJacobiDampingFactor = 0.67;

template <typename Callback>
void dispatchScalarSmootherCells(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && count >= 2U * parallelScalarSmootherChunkSize) {
        const std::size_t chunkCount = (count + parallelScalarSmootherChunkSize - 1U) / parallelScalarSmootherChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * parallelScalarSmootherChunkSize;
            const std::size_t end = std::min(begin + parallelScalarSmootherChunkSize, count);
            callback(begin, end);
        });
    } else {
        callback(0U, count);
    }
}

void relaxScalarGaussSeidelRow(std::size_t row, double scale, const std::size_t* rowOffsets,
                               const std::uint32_t* neighbors, const double* conductances,
                               const double* inverseDiagonalData, const double* rightHandSideData,
                               double* solutionData) noexcept {
    double sum = rightHandSideData[row];
    const std::size_t begin = rowOffsets[row];
    const std::size_t end = rowOffsets[row + 1U];
    for (std::size_t slot = begin; slot < end; ++slot) {
        sum += scale * conductances[slot] * solutionData[neighbors[slot]];
    }
    solutionData[row] = inverseDiagonalData[row] * sum;
}

void dampedScalarJacobiSweep(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                             std::span<const double> rightHandSide, std::span<const double> currentSolution,
                             std::span<double> nextSolution, core::WorkQueue* workQueue) {
    const double scale = matrix.conductanceScale;
    const auto* diagonals = matrix.diagonalEntries.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* conductances = matrix.neighborConductances.data();
    const auto* inverseDiagonalData = inverseDiagonals.data();
    const auto* rightHandSideData = rightHandSide.data();
    const auto* currentData = currentSolution.data();
    auto* nextData = nextSolution.data();

    dispatchScalarSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
        for (std::size_t row = beginRow; row < endRow; ++row) {
            double product = diagonals[row] * currentData[row];
            const std::size_t begin = rowOffsets[row];
            const std::size_t end = rowOffsets[row + 1U];
            for (std::size_t slot = begin; slot < end; ++slot) {
                product -= scale * conductances[slot] * currentData[neighbors[slot]];
            }
            nextData[row] = currentData[row] +
                            scalarJacobiDampingFactor * inverseDiagonalData[row] * (rightHandSideData[row] - product);
        }
    });
}

} // namespace

void runScalarGaussSeidelSweep(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                               std::span<const double> rightHandSide, std::span<double> solution,
                               bool reverse) noexcept {
    const std::size_t count = matrix.cellCount;
    const double scale = matrix.conductanceScale;
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* conductances = matrix.neighborConductances.data();
    const auto* inverseDiagonalData = inverseDiagonals.data();
    const auto* rightHandSideData = rightHandSide.data();
    auto* solutionData = solution.data();

    if (reverse) {
        for (std::size_t row = count; row-- > 0U;) {
            relaxScalarGaussSeidelRow(row, scale, rowOffsets, neighbors, conductances, inverseDiagonalData,
                                      rightHandSideData, solutionData);
        }
    } else {
        for (std::size_t row = 0U; row < count; ++row) {
            relaxScalarGaussSeidelRow(row, scale, rowOffsets, neighbors, conductances, inverseDiagonalData,
                                      rightHandSideData, solutionData);
        }
    }
}

void computeScalarResidual(const ScalarMatrixView& matrix, std::span<const double> rightHandSide,
                           std::span<const double> solution, std::span<double> residualOut,
                           core::WorkQueue* workQueue) {
    const double scale = matrix.conductanceScale;
    const auto* diagonals = matrix.diagonalEntries.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* conductances = matrix.neighborConductances.data();
    const auto* rightHandSideData = rightHandSide.data();
    const auto* solutionData = solution.data();
    auto* residualData = residualOut.data();

    dispatchScalarSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
        for (std::size_t row = beginRow; row < endRow; ++row) {
            double product = diagonals[row] * solutionData[row];
            const std::size_t begin = rowOffsets[row];
            const std::size_t end = rowOffsets[row + 1U];
            for (std::size_t slot = begin; slot < end; ++slot) {
                product -= scale * conductances[slot] * solutionData[neighbors[slot]];
            }
            residualData[row] = rightHandSideData[row] - product;
        }
    });
}

void applyScalarPreSmooth(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                          std::span<const double> rightHandSide, std::span<double> solution,
                          std::vector<double>& scratch, core::WorkQueue* workQueue) {
    if (matrix.cellCount < parallelScalarSmoothingCellThreshold) {
        runScalarGaussSeidelSweep(matrix, inverseDiagonals, rightHandSide, solution, false);
        return;
    }
    if (scratch.size() < matrix.cellCount) {
        scratch.resize(matrix.cellCount, 0.0);
    }
    dispatchScalarSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
        for (std::size_t row = beginRow; row < endRow; ++row) {
            scratch[row] = scalarJacobiDampingFactor * inverseDiagonals[row] * rightHandSide[row];
        }
    });
    dampedScalarJacobiSweep(matrix, inverseDiagonals, rightHandSide, std::span{scratch.data(), matrix.cellCount},
                            solution, workQueue);
}

void applyScalarPostSmooth(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                           std::span<const double> rightHandSide, std::span<double> solution,
                           std::vector<double>& scratch, core::WorkQueue* workQueue) {
    if (matrix.cellCount < parallelScalarSmoothingCellThreshold) {
        runScalarGaussSeidelSweep(matrix, inverseDiagonals, rightHandSide, solution, true);
        return;
    }
    if (scratch.size() < matrix.cellCount) {
        scratch.resize(matrix.cellCount, 0.0);
    }
    const std::span<double> scratchView{scratch.data(), matrix.cellCount};
    dampedScalarJacobiSweep(matrix, inverseDiagonals, rightHandSide, solution, scratchView, workQueue);
    dampedScalarJacobiSweep(matrix, inverseDiagonals, rightHandSide, scratchView, solution, workQueue);
}

} // namespace derivean::simulation::sphericalMultigrid
