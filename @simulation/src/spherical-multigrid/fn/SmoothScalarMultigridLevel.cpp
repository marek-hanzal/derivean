// Spherical multigrid damped Jacobi smoother using portable Google Highway SIMD updates (docs/credits.md).
#include "spherical-multigrid/fn/SmoothScalarMultigridLevel.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

constexpr std::size_t parallelScalarSmootherChunkSize = 2048U;
// For SPD M-matrices with non-negative off-diagonal conductances, rho(D^{-1} A) <= 2; omega = 0.67 is strictly SPD.
constexpr double scalarJacobiDampingFactor = 0.67;

template <typename Callback>
void dispatchScalarSmootherCells(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && count >= parallelScalarSmoothingCellThreshold) {
        const std::size_t chunkSize =
            (count >= 20000U) ? parallelScalarSmootherChunkSize : ((count >= 8192U) ? 1024U : 256U);
        const std::size_t chunkCount = (count + chunkSize - 1U) / chunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * chunkSize;
            const std::size_t end = std::min(begin + chunkSize, count);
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
    double neighborSum = 0.0;
    const std::size_t begin = rowOffsets[row];
    const std::size_t end = rowOffsets[row + 1U];
    for (std::size_t slot = begin; slot < end; ++slot) {
        neighborSum += conductances[slot] * solutionData[neighbors[slot]];
    }
    solutionData[row] = inverseDiagonalData[row] * (rightHandSideData[row] + scale * neighborSum);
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
            double neighborSum = 0.0;
            const std::size_t begin = rowOffsets[row];
            const std::size_t end = rowOffsets[row + 1U];
            for (std::size_t slot = begin; slot < end; ++slot) {
                neighborSum += conductances[slot] * currentData[neighbors[slot]];
            }
            const double product = diagonals[row] * currentData[row] - scale * neighborSum;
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
            double neighborSum = 0.0;
            const std::size_t begin = rowOffsets[row];
            const std::size_t end = rowOffsets[row + 1U];
            for (std::size_t slot = begin; slot < end; ++slot) {
                neighborSum += conductances[slot] * solutionData[neighbors[slot]];
            }
            residualData[row] = rightHandSideData[row] - (diagonals[row] * solutionData[row] - scale * neighborSum);
        }
    });
}

void multiplyScalarMatrix(const ScalarMatrixView& matrix, std::span<const double> input, std::span<double> output,
                          core::WorkQueue* workQueue) {
    const double scale = matrix.conductanceScale;
    const auto* diagonals = matrix.diagonalEntries.data();
    const auto* rowOffsets = matrix.rowOffsets.data();
    const auto* neighbors = matrix.neighborCells.data();
    const auto* conductances = matrix.neighborConductances.data();
    const auto* inputData = input.data();
    auto* outputData = output.data();

    dispatchScalarSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
        for (std::size_t row = beginRow; row < endRow; ++row) {
            double neighborSum = 0.0;
            const std::size_t begin = rowOffsets[row];
            const std::size_t end = rowOffsets[row + 1U];
            for (std::size_t slot = begin; slot < end; ++slot) {
                neighborSum += conductances[slot] * inputData[neighbors[slot]];
            }
            outputData[row] = diagonals[row] * inputData[row] - scale * neighborSum;
        }
    });
}

void refreshScalarMultigridFinestInverseDiagonals(const ScalarMatrixView& finestMatrix,
                                                  ScalarMultigridHierarchy& hierarchyInOut,
                                                  core::WorkQueue* workQueue) {
    const std::size_t cellCount = finestMatrix.cellCount;
    hierarchyInOut.finestInverseDiagonalEntries.resize(cellCount);
    const double* diagonals = finestMatrix.diagonalEntries.data();
    double* inverseDiagonals = hierarchyInOut.finestInverseDiagonalEntries.data();
    dispatchScalarSmootherCells(cellCount, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
        for (std::size_t row = beginRow; row < endRow; ++row) {
            const double diagonal = diagonals[row];
            inverseDiagonals[row] = (diagonal > 0.0) ? (1.0 / diagonal) : 0.0;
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
    const double* inverseDiagonalData = inverseDiagonals.data();
    const double* rightHandSideData = rightHandSide.data();
    double* scratchData = scratch.data();
    dispatchScalarSmootherCells(matrix.cellCount, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
        const highway::ScalableTag<double> doubleTag;
        const std::size_t laneCount = highway::Lanes(doubleTag);
        const auto dampingVector = highway::Set(doubleTag, scalarJacobiDampingFactor);
        std::size_t row = beginRow;
        for (; row + laneCount <= endRow; row += laneCount) {
            const auto product =
                highway::Mul(dampingVector, highway::Mul(highway::LoadU(doubleTag, inverseDiagonalData + row),
                                                         highway::LoadU(doubleTag, rightHandSideData + row)));
            highway::StoreU(product, doubleTag, scratchData + row);
        }
        for (; row < endRow; ++row) {
            scratchData[row] = scalarJacobiDampingFactor * inverseDiagonalData[row] * rightHandSideData[row];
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
