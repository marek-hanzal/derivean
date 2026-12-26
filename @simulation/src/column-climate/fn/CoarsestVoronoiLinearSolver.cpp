#include "column-climate/fn/CoarsestVoronoiLinearSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>

namespace derivean::simulation::columnClimate {

void factorCoarsestVoronoiLevelPartialPivot(const SparseVoronoiCoarseMatrixLevel& coarsestLevel,
                                            DensePartialPivotFactorization& factorizationOut) {
    const std::uint32_t dimension = coarsestLevel.cellCount;
    factorizationOut.dimension = dimension;
    factorizationOut.valid = false;
    if (dimension == 0U || dimension > 256U) {
        return;
    }

    const std::size_t matrixSize = static_cast<std::size_t>(dimension) * dimension;
    factorizationOut.factoredEntries.assign(matrixSize, 0.0);
    factorizationOut.pivotIndices.resize(dimension);
    std::iota(factorizationOut.pivotIndices.begin(), factorizationOut.pivotIndices.end(), 0U);
    double* matrix = factorizationOut.factoredEntries.data();

    double maximumDiagonalMagnitude = 0.0;
    for (std::uint32_t row = 0U; row < dimension; ++row) {
        const std::size_t rowBase = static_cast<std::size_t>(row) * dimension;
        if (coarsestLevel.activeCellMask[row] == 0U) {
            matrix[rowBase + row] = 1.0;
            continue;
        }
        const double diagonal = coarsestLevel.diagonalWeights[row];
        matrix[rowBase + row] = diagonal;
        maximumDiagonalMagnitude = std::max(maximumDiagonalMagnitude, std::abs(diagonal));
        const std::uint32_t rowBegin = coarsestLevel.rowOffsets[row];
        const std::uint32_t rowEnd = coarsestLevel.rowOffsets[row + 1U];
        for (std::uint32_t entry = rowBegin; entry < rowEnd; ++entry) {
            matrix[rowBase + coarsestLevel.neighborCellIndices[entry]] = coarsestLevel.offDiagonalWeights[entry];
        }
    }
    const double minimumPivotMagnitude = 1.0e-12 * std::max(maximumDiagonalMagnitude, 1.0e-30);

    for (std::uint32_t column = 0U; column < dimension; ++column) {
        std::uint32_t pivotRow = column;
        double pivotMagnitude = std::abs(matrix[static_cast<std::size_t>(column) * dimension + column]);
        for (std::uint32_t candidate = column + 1U; candidate < dimension; ++candidate) {
            const double magnitude = std::abs(matrix[static_cast<std::size_t>(candidate) * dimension + column]);
            if (magnitude > pivotMagnitude) {
                pivotMagnitude = magnitude;
                pivotRow = candidate;
            }
        }
        if (!std::isfinite(pivotMagnitude) || pivotMagnitude <= minimumPivotMagnitude) {
            return;
        }
        if (pivotRow != column) {
            std::swap(factorizationOut.pivotIndices[column], factorizationOut.pivotIndices[pivotRow]);
            double* columnRowPointer = matrix + static_cast<std::size_t>(column) * dimension;
            double* pivotRowPointer = matrix + static_cast<std::size_t>(pivotRow) * dimension;
            for (std::uint32_t entry = 0U; entry < dimension; ++entry) {
                std::swap(columnRowPointer[entry], pivotRowPointer[entry]);
            }
        }
        const double pivotValue = matrix[static_cast<std::size_t>(column) * dimension + column];
        if (!std::isfinite(pivotValue) || std::abs(pivotValue) <= minimumPivotMagnitude) {
            return;
        }
        const double inversePivot = 1.0 / pivotValue;
        if (!std::isfinite(inversePivot)) {
            return;
        }
        const double* pivotRowPointer = matrix + static_cast<std::size_t>(column) * dimension;
        for (std::uint32_t row = column + 1U; row < dimension; ++row) {
            double* rowPointer = matrix + static_cast<std::size_t>(row) * dimension;
            const double multiplier = rowPointer[column] * inversePivot;
            rowPointer[column] = multiplier;
            for (std::uint32_t entry = column + 1U; entry < dimension; ++entry) {
                rowPointer[entry] -= multiplier * pivotRowPointer[entry];
            }
        }
    }
    factorizationOut.valid = true;
}

void solveCoarsestVoronoiLevelPartialPivot(const DensePartialPivotFactorization& factorization,
                                           std::span<const double> rightHandSide, std::span<double> solutionOut,
                                           std::vector<double>& permutedRightHandSideScratch) {
    const std::uint32_t dimension = factorization.dimension;
    if (permutedRightHandSideScratch.size() < dimension) {
        permutedRightHandSideScratch.resize(dimension);
    }
    const double* matrix = factorization.factoredEntries.data();
    double* workspace = permutedRightHandSideScratch.data();

    for (std::uint32_t row = 0U; row < dimension; ++row) {
        double sum = rightHandSide[factorization.pivotIndices[row]];
        const double* rowPointer = matrix + static_cast<std::size_t>(row) * dimension;
        for (std::uint32_t column = 0U; column < row; ++column) {
            sum -= rowPointer[column] * workspace[column];
        }
        workspace[row] = std::isfinite(sum) ? sum : 0.0;
    }
    for (std::uint32_t row = dimension; row-- > 0U;) {
        double sum = workspace[row];
        const double* rowPointer = matrix + static_cast<std::size_t>(row) * dimension;
        for (std::uint32_t column = row + 1U; column < dimension; ++column) {
            sum -= rowPointer[column] * solutionOut[column];
        }
        const double pivotValue = rowPointer[row];
        const double solvedValue = (std::isfinite(pivotValue) && pivotValue != 0.0) ? (sum / pivotValue) : 0.0;
        solutionOut[row] = std::isfinite(solvedValue) ? solvedValue : 0.0;
    }
}

} // namespace derivean::simulation::columnClimate
