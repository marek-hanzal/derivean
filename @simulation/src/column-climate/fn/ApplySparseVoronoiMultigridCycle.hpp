#pragma once

#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"

#include <cstddef>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

// Applies one deterministic 1T == NT active-cell-aware non-symmetric spherical geometric multigrid V-cycle
// approximating M^{-1} * rightHandSide for right-preconditioned BiCGSTAB.
void applySparseVoronoiMultigridCycle(const SparseVoronoiLinearSystem& finestSystem,
                                      SparseVoronoiMultigridHierarchy& hierarchy,
                                      std::span<const double> finestInverseDiagonal,
                                      std::span<const double> rightHandSide, std::span<double> solutionOut,
                                      std::size_t chunkSize, core::WorkQueue* activeWorkQueue);

} // namespace derivean::simulation::columnClimate
