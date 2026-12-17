// Coarsest-level dense Cholesky factorization and unit-stride SIMD triangular solves using Google Highway
// (docs/credits.md, Google Highway).
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <hwy/highway.h>

#include <cmath>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

[[nodiscard]] double computeContiguousDotProduct(const double* left, const double* right, std::size_t count) noexcept {
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    auto vectorSum = highway::Zero(doubleTag);
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        vectorSum = highway::MulAdd(highway::LoadU(doubleTag, left + index), highway::LoadU(doubleTag, right + index),
                                    vectorSum);
    }
    double sum = highway::ReduceSum(doubleTag, vectorSum);
    for (; index < count; ++index) {
        sum += left[index] * right[index];
    }
    return sum;
}

void subtractScaledRow(const double* rowData, double scale, double* targetData, std::size_t count) noexcept {
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto scaleVector = highway::Set(doubleTag, scale);
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        const auto updated = highway::NegMulAdd(scaleVector, highway::LoadU(doubleTag, rowData + index),
                                                highway::LoadU(doubleTag, targetData + index));
        highway::StoreU(updated, doubleTag, targetData + index);
    }
    for (; index < count; ++index) {
        targetData[index] -= scale * rowData[index];
    }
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
    factorOut.inverseDiagonals.assign(dimension, 0.0);
    auto* factorData = factorOut.lowerTriangle.data();
    auto* inverseDiagonalData = factorOut.inverseDiagonals.data();

    for (std::size_t row = 0U; row < dimension; ++row) {
        const std::size_t rowOffset = (row * (row + 1U)) / 2U;
        double* rowData = factorData + rowOffset;
        for (std::size_t column = 0U; column < row; ++column) {
            const std::size_t columnOffset = (column * (column + 1U)) / 2U;
            const double dot = computeContiguousDotProduct(rowData, factorData + columnOffset, column);
            rowData[column] = (lowerTriangleMatrix[rowOffset + column] - dot) * inverseDiagonalData[column];
        }
        const double diagonalDot = computeContiguousDotProduct(rowData, rowData, row);
        const double diagonalResidual = lowerTriangleMatrix[rowOffset + row] - diagonalDot;
        if (!(diagonalResidual > 0.0) || !std::isfinite(diagonalResidual)) {
            return false;
        }
        const double diagonalValue = std::sqrt(diagonalResidual);
        rowData[row] = diagonalValue;
        inverseDiagonalData[row] = 1.0 / diagonalValue;
    }
    return true;
}

void solveDenseCholesky(const DenseCholeskyFactor& factor, std::span<const double> rightHandSide,
                        std::span<double> solutionOut) noexcept {
    const std::size_t dimension = factor.dimension;
    if (dimension == 0U || rightHandSide.size() != dimension || solutionOut.size() != dimension ||
        factor.inverseDiagonals.size() != dimension) {
        return;
    }
    const auto* factorData = factor.lowerTriangle.data();
    const auto* inverseDiagonalData = factor.inverseDiagonals.data();
    const auto* rightHandSideData = rightHandSide.data();
    auto* solutionData = solutionOut.data();

    // Forward substitution (unit-stride SIMD dot): L * y = b
    for (std::size_t row = 0U; row < dimension; ++row) {
        const std::size_t rowOffset = (row * (row + 1U)) / 2U;
        const double dot = computeContiguousDotProduct(factorData + rowOffset, solutionData, row);
        solutionData[row] = (rightHandSideData[row] - dot) * inverseDiagonalData[row];
    }

    // Backward substitution (unit-stride row-major SIMD SAXPY): L^T * x = y
    for (std::size_t row = dimension; row-- > 0U;) {
        const std::size_t rowOffset = (row * (row + 1U)) / 2U;
        const double pivot = solutionData[row] * inverseDiagonalData[row];
        solutionData[row] = pivot;
        subtractScaledRow(factorData + rowOffset, pivot, solutionData, row);
    }
}

} // namespace derivean::simulation::sphericalMultigrid
