#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"

#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

// Deterministic 1T == NT right-preconditioned BiCGSTAB solver (van der Vorst 1992, SIAM J. Sci. Stat. Comput.
// 13(2):631-644) supporting diagonal Jacobi or non-symmetric spherical geometric multigrid V-cycle preconditioning
// (Notay 2010; docs/credits.md) with safeguarded damped-Jacobi restarts for general non-symmetric Voronoi M-matrices.
// Uses fixed-chunk compensated reductions across WorkQueue so 1T and NT executions are bitwise identical.
[[nodiscard]] SparseVoronoiSolveResult solveSparseVoronoiLinearSystem(
    const SparseVoronoiLinearSystem& linearSystem, std::vector<double>& solution,
    SparseVoronoiSolverWorkspace& workspace, bool warmStartFromSolution = false, core::WorkQueue* workQueue = nullptr,
    double relativeTolerance = sparseVoronoiSolverDefaultRelativeTolerance,
    std::uint32_t maximumIterations = sparseVoronoiSolverDefaultMaximumIterations,
    SparseVoronoiMultigridHierarchy* multigridHierarchy = nullptr);

// Convenience overload allocating a temporary workspace for one-off solves.
[[nodiscard]] SparseVoronoiSolveResult solveSparseVoronoiLinearSystem(
    const SparseVoronoiLinearSystem& linearSystem, std::vector<double>& solution, bool warmStartFromSolution = false,
    core::WorkQueue* workQueue = nullptr, double relativeTolerance = sparseVoronoiSolverDefaultRelativeTolerance,
    std::uint32_t maximumIterations = sparseVoronoiSolverDefaultMaximumIterations,
    SparseVoronoiMultigridHierarchy* multigridHierarchy = nullptr);

} // namespace derivean::simulation::columnClimate
