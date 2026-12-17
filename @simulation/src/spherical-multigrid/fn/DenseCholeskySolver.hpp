#pragma once

#include <cstddef>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {

// Compact row-major lower-triangular Cholesky factor L (A = L * L^T) for small SPD coarsest-level systems (L=1).
struct DenseCholeskyFactor {
    std::size_t dimension = 0U;
    // Packed row-major lower triangle: element (row, column) for column <= row sits at row * (row + 1) / 2 + column.
    std::vector<double> lowerTriangle;
    // Precomputed 1.0 / L(row, row) eliminating scalar divisions during forward and backward substitution.
    std::vector<double> inverseDiagonals;
};

[[nodiscard]] bool factorDenseSymmetricPositiveDefinite(std::size_t dimension,
                                                        std::span<const double> lowerTriangleMatrix,
                                                        DenseCholeskyFactor& factorOut);

void solveDenseCholesky(const DenseCholeskyFactor& factor, std::span<const double> rightHandSide,
                        std::span<double> solutionOut) noexcept;

} // namespace derivean::simulation::sphericalMultigrid
