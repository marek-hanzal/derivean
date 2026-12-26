#pragma once

#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::columnClimate {

// Factors a small non-symmetric coarsest Voronoi matrix (L1, 42 cells) using Gaussian elimination with partial
// pivoting. Sets factorizationOut.valid = false if any pivot falls near zero so the V-cycle falls back cleanly.
void factorCoarsestVoronoiLevelPartialPivot(const SparseVoronoiCoarseMatrixLevel& coarsestLevel,
                                            DensePartialPivotFactorization& factorizationOut);

// Solves A * x = b using a valid dense partial-pivoting LU factorization produced by
// factorCoarsestVoronoiLevelPartialPivot.
void solveCoarsestVoronoiLevelPartialPivot(const DensePartialPivotFactorization& factorization,
                                           std::span<const double> rightHandSide, std::span<double> solutionOut,
                                           std::vector<double>& permutedRightHandSideScratch) noexcept;

} // namespace derivean::simulation::columnClimate
