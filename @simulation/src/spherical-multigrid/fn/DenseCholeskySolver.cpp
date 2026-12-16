#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <cmath>

namespace derivean::simulation::sphericalMultigrid {
namespace {

[[nodiscard]] constexpr std::size_t lowerTriangleOffset(std::size_t row, std::size_t column) noexcept {
    return (row * (row + 1U)) / 2U + column;
}

} // namespace

bool factorDenseSymmetricPositiveDefinite(std::size_t dimension, std::span<const double> lowerTriangleMatrix,
                                          DenseCholeskyFactor& factorOut) {
    const std::size_t expectedEntries = (dimension * (dimension + 1U)) / 2U;
    if (dimension == 0U || lowerTriangleMatrix.size() != expectedEntries) {
        return false;
    }
    factorOut.dimension = dimension;
    factorOut.lowerTriangle.assign(expectedEntries, 0.0);
    auto* factorData = factorOut.lowerTriangle.data();

    for (std::size_t row = 0U; row < dimension; ++row) {
        const std::size_t rowOffset = (row * (row + 1U)) / 2U;
        for (std::size_t column = 0U; column <= row; ++column) {
            const std::size_t columnOffset = (column * (column + 1U)) / 2U;
            double sum = lowerTriangleMatrix[rowOffset + column];
            for (std::size_t inner = 0U; inner < column; ++inner) {
                sum -= factorData[rowOffset + inner] * factorData[columnOffset + inner];
            }
            if (row == column) {
                if (!(sum > 0.0) || !std::isfinite(sum)) {
                    return false;
                }
                factorData[rowOffset + row] = std::sqrt(sum);
            } else {
                factorData[rowOffset + column] = sum / factorData[columnOffset + column];
            }
        }
    }
    return true;
}

void solveDenseCholesky(const DenseCholeskyFactor& factor, std::span<const double> rightHandSide,
                        std::span<double> solutionOut) noexcept {
    const std::size_t dimension = factor.dimension;
    if (dimension == 0U || rightHandSide.size() != dimension || solutionOut.size() != dimension) {
        return;
    }
    const auto* factorData = factor.lowerTriangle.data();
    const auto* rightHandSideData = rightHandSide.data();
    auto* solutionData = solutionOut.data();

    // Forward substitution: L * y = b
    for (std::size_t row = 0U; row < dimension; ++row) {
        const std::size_t rowOffset = (row * (row + 1U)) / 2U;
        double sum = rightHandSideData[row];
        for (std::size_t column = 0U; column < row; ++column) {
            sum -= factorData[rowOffset + column] * solutionData[column];
        }
        solutionData[row] = sum / factorData[rowOffset + row];
    }

    // Backward substitution: L^T * x = y
    for (std::size_t row = dimension; row-- > 0U;) {
        double sum = solutionData[row];
        for (std::size_t lowerRow = row + 1U; lowerRow < dimension; ++lowerRow) {
            sum -= factorData[lowerTriangleOffset(lowerRow, row)] * solutionData[lowerRow];
        }
        solutionData[row] = sum / factorData[lowerTriangleOffset(row, row)];
    }
}

} // namespace derivean::simulation::sphericalMultigrid
