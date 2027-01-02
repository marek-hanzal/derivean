#pragma once

#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"

#include <cstddef>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

// Returns true if the cached multigrid hierarchy is built and its finest spherical level matches cellCount.
[[nodiscard]] inline bool isSparseVoronoiMultigridCompatible(const SparseVoronoiMultigridHierarchy* hierarchy,
                                                             std::size_t cellCount) noexcept {
    return (hierarchy != nullptr) && hierarchy->topologyReady && !hierarchy->coarseLevels.empty() &&
           static_cast<bool>(hierarchy->geometryHierarchy) && !hierarchy->geometryHierarchy->gridsByLevel.empty() &&
           (hierarchy->geometryHierarchy->gridsByLevel.back()->totalCellCount == cellCount);
}

// Applies one deterministic 1T == NT active-cell-aware non-symmetric spherical geometric multigrid V-cycle
// approximating M^{-1} * rightHandSide for right-preconditioned BiCGSTAB.
void applySparseVoronoiMultigridCycle(const SparseVoronoiLinearSystem& finestSystem,
                                      SparseVoronoiMultigridHierarchy& hierarchy,
                                      std::span<const double> finestInverseDiagonal,
                                      std::span<const double> rightHandSide, std::span<double> solutionOut,
                                      std::size_t chunkSize, core::WorkQueue* activeWorkQueue,
                                      bool* allFiniteOut = nullptr);

} // namespace derivean::simulation::columnClimate
