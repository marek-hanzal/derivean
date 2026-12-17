#pragma once

#include "spherical-multigrid/schema/TangentBlockMultigridOperator.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

// Builds a strictly symmetric SPD 2x2-block Galerkin coarse hierarchy A_c = P^T A_f P over @world's Voronoi levels
// using exact geodesic SO(2) tangent parallel-transport prolongation matrices.
[[nodiscard]] std::expected<TangentBlockMultigridHierarchy, std::string> buildTangentBlockMultigridHierarchy(
    const TangentBlockMatrixView& finestMatrix, std::uint32_t finestSubdivisionLevel,
    std::uint32_t coarseCycleCount = 2U, core::WorkQueue* workQueue = nullptr);

// Refreshes finest-level scaled single-precision matrix entries from an updated operator while keeping the
// coarsened Galerkin hierarchy and inverse diagonals frozen (exact match to live-matrix finest smoothing).
void refreshTangentBlockFinestFloatEntries(const TangentBlockMatrixView& finestMatrix,
                                           TangentBlockMultigridHierarchy& hierarchyInOut,
                                           core::WorkQueue* workQueue = nullptr);

// Applies one strictly symmetric SPD 2x2-block multigrid cycle approximating A^{-1} * rightHandSide -> solutionOut.
// Vectors use interleaved layout [east_0, north_0, east_1, north_1, ...].
void applyTangentBlockMultigridPreconditioner(const TangentBlockMatrixView& finestMatrix,
                                              const TangentBlockMultigridHierarchy& hierarchy,
                                              std::span<const double> rightHandSide, std::span<double> solutionOut,
                                              TangentBlockMultigridWorkspace& workspace,
                                              core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::sphericalMultigrid
