#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/QuadricErrorFunction.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring::detail {

struct SymmetricEigenDecomposition {
    std::array<double, 3> eigenvalues{0.0, 0.0, 0.0};
    std::array<glm::dvec3, 3> eigenvectors{
        glm::dvec3{1.0, 0.0, 0.0},
        glm::dvec3{0.0, 1.0, 0.0},
        glm::dvec3{0.0, 0.0, 1.0},
    };
};

// Cyclic Jacobi symmetric eigendecomposition following Golub and Van Loan (2013, sections 8.5.2-8.5.5).
[[nodiscard]] inline SymmetricEigenDecomposition decomposeSymmetricCovariance(
    const QuadricErrorFunction& quadricErrorFunction) noexcept {
    std::array<std::array<double, 3>, 3> matrix{{
        {quadricErrorFunction.covarianceXX, quadricErrorFunction.covarianceXY, quadricErrorFunction.covarianceXZ},
        {quadricErrorFunction.covarianceXY, quadricErrorFunction.covarianceYY, quadricErrorFunction.covarianceYZ},
        {quadricErrorFunction.covarianceXZ, quadricErrorFunction.covarianceYZ, quadricErrorFunction.covarianceZZ},
    }};
    std::array<std::array<double, 3>, 3> basis{{
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0},
    }};

    constexpr std::array<std::array<std::size_t, 2>, 3> pivotPairs{{{0U, 1U}, {0U, 2U}, {1U, 2U}}};

    for (std::uint32_t sweepIndex = 0U; sweepIndex < defaultQuadricJacobiMaximumSweeps; ++sweepIndex) {
        const double maximumOffDiagonal =
            std::max({std::abs(matrix[0][1]), std::abs(matrix[0][2]), std::abs(matrix[1][2])});
        if (maximumOffDiagonal <= defaultQuadricJacobiOffDiagonalTolerance) {
            break;
        }

        for (const auto& pivotPair : pivotPairs) {
            const std::size_t rowIndex = pivotPair[0];
            const std::size_t columnIndex = pivotPair[1];
            const double offDiagonalValue = matrix[rowIndex][columnIndex];
            if (std::abs(offDiagonalValue) <= defaultQuadricJacobiOffDiagonalTolerance) {
                continue;
            }

            const double diagonalDifference = matrix[columnIndex][columnIndex] - matrix[rowIndex][rowIndex];
            const double halfRatio = diagonalDifference / (2.0 * offDiagonalValue);
            const double absoluteHalfRatio = std::abs(halfRatio);
            const double rootTerm =
                absoluteHalfRatio > 1.0e100 ? absoluteHalfRatio : std::sqrt(1.0 + halfRatio * halfRatio);
            const double tangent = halfRatio >= 0.0 ? (1.0 / (halfRatio + rootTerm)) : (-1.0 / (-halfRatio + rootTerm));
            // |tangent| <= 1.0 unconditionally, so 1.0 + tangent^2 lies in [1.0, 2.0] with zero overflow risk.
            const double cosine = 1.0 / std::sqrt(1.0 + tangent * tangent);
            const double sine = tangent * cosine;

            matrix[rowIndex][rowIndex] -= tangent * offDiagonalValue;
            matrix[columnIndex][columnIndex] += tangent * offDiagonalValue;
            matrix[rowIndex][columnIndex] = 0.0;
            matrix[columnIndex][rowIndex] = 0.0;

            const std::size_t remainingIndex = 3U - rowIndex - columnIndex;
            const double rotatedRemainingRow =
                cosine * matrix[remainingIndex][rowIndex] - sine * matrix[remainingIndex][columnIndex];
            const double rotatedRemainingColumn =
                sine * matrix[remainingIndex][rowIndex] + cosine * matrix[remainingIndex][columnIndex];
            matrix[remainingIndex][rowIndex] = rotatedRemainingRow;
            matrix[rowIndex][remainingIndex] = rotatedRemainingRow;
            matrix[remainingIndex][columnIndex] = rotatedRemainingColumn;
            matrix[columnIndex][remainingIndex] = rotatedRemainingColumn;

            for (std::size_t basisRow = 0U; basisRow < 3U; ++basisRow) {
                const double rotatedBasisRow = cosine * basis[basisRow][rowIndex] - sine * basis[basisRow][columnIndex];
                const double rotatedBasisColumn =
                    sine * basis[basisRow][rowIndex] + cosine * basis[basisRow][columnIndex];
                basis[basisRow][rowIndex] = rotatedBasisRow;
                basis[basisRow][columnIndex] = rotatedBasisColumn;
            }
        }
    }

    SymmetricEigenDecomposition decomposition{};
    for (std::size_t axisIndex = 0U; axisIndex < 3U; ++axisIndex) {
        decomposition.eigenvalues[axisIndex] = matrix[axisIndex][axisIndex];
        decomposition.eigenvectors[axisIndex] =
            glm::dvec3{basis[0][axisIndex], basis[1][axisIndex], basis[2][axisIndex]};
    }
    return decomposition;
}

} // namespace derivean::engine::dualContouring::detail
