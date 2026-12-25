#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate {

// Fixed-width row matching spherical Voronoi 5/6-neighbor topology for deterministic fixed-order matrix-vector action:
//   (A * x)_i = diagonalWeight * x_i + sum_{slot = 0}^{neighborCount - 1} offDiagonalWeights[slot] * x_{neighbor[slot]}
// Inactive Dirichlet cells (e.g., land cells in ocean streamfunction solves) use diagonalWeight = 1.0, neighborCount =
// 0.
struct SparseVoronoiMatrixRow {
    std::array<std::uint32_t, 6U> neighborCellIndices{0U, 0U, 0U, 0U, 0U, 0U};
    std::array<double, 6U> offDiagonalWeights{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double diagonalWeight = 1.0;
    std::uint8_t neighborCount = 0U;
};

// General non-symmetric sparse linear system A * x = b on a VoronoiSphereGrid (screened Helmholtz, Stommel vorticity,
// lateral thermal advection-diffusion, and atmospheric moisture advection-diffusion).
struct SparseVoronoiLinearSystem {
    std::vector<SparseVoronoiMatrixRow> rows;
    std::vector<double> rightHandSide;
};

// Reusable scratch workspace eliminating repeated heap allocations across sequential climate PDE solves.
struct SparseVoronoiSolverWorkspace {
    std::vector<double> inverseDiagonal;
    std::vector<double> residual;
    std::vector<double> shadowResidual;
    std::vector<double> searchDirection;
    std::vector<double> preconditionedDirection;
    std::vector<double> matrixTimesDirection;
    std::vector<double> intermediateResidual;
    std::vector<double> preconditionedIntermediate;
    std::vector<double> matrixTimesIntermediate;
    std::vector<double> jacobiScratch;
    std::vector<double> chunkPrimarySums;
    std::vector<double> chunkSecondarySums;
};

// Convergence diagnostics returned by solveSparseVoronoiLinearSystem.
struct SparseVoronoiSolveResult {
    std::uint32_t iterations = 0U;
    double initialResidualNorm = 0.0;
    double finalResidualNorm = 0.0;
    double relativeResidual = 0.0;
    bool converged = false;
};

} // namespace derivean::simulation::columnClimate
