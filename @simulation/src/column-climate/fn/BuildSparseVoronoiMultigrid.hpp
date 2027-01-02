#pragma once

#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"

#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

// Builds the active-cell-aware piecewise-constant Galerkin hierarchy A_c = P_0^T A P_0 across levels
// (finestSubdivisionLevel - 1) down to L1 with upwind-clamped symmetric diffusion rescaling (cancelling 2x 4:1
// aggregation Laplacian inflation while keeping mass and skew-symmetric advection exact) and L1 dense LU factorization.
// When finestBaseTransportDiagonal is provided, also tracks invariant coarse transport diagonals for fast Newton steps.
[[nodiscard]] bool buildSparseVoronoiMultigridHierarchy(const SparseVoronoiLinearSystem& finestSystem,
                                                        std::uint32_t finestSubdivisionLevel,
                                                        SparseVoronoiMultigridHierarchy& hierarchyOut,
                                                        double coarseCorrectionOverrelaxation = 1.0,
                                                        std::span<const double> finestBaseTransportDiagonal = {},
                                                        core::WorkQueue* workQueue = nullptr);

// Fast diagonal-only hierarchy update for Newton iterations with invariant off-diagonal transport weights: refreshes
// coarse diagonal entries from (finestDiagonal - finestBaseTransportDiagonal) and re-factors the L1 dense LU.
void refreshSparseVoronoiMultigridDiagonals(const SparseVoronoiLinearSystem& finestSystem,
                                            std::span<const double> finestBaseTransportDiagonal,
                                            SparseVoronoiMultigridHierarchy& hierarchyInOut,
                                            core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnClimate
