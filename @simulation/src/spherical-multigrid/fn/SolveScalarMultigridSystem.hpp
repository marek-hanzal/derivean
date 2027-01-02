#pragma once

#include "spherical-multigrid/schema/ScalarMultigridOperator.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

// Cached multigrid hierarchy for scalar PCG solves (Krylov and multigrid scratch vectors are shared per thread via
// ThreadLocalTypedVectorPool so multi-slot Helmholtz cache banks never retain duplicate scratch buffers).
struct ScalarConjugateGradientWorkspace {
    std::vector<double> chunkDotSums;
    std::optional<ScalarMultigridHierarchy> multigridHierarchy;
};

// Updates searchDirectionInOut = preconditionedResidual + directionScale * searchDirectionInOut using Highway SIMD.
void updateConjugateGradientSearchDirection(std::span<const double> preconditionedResidual, double directionScale,
                                            std::span<double> searchDirectionInOut,
                                            core::WorkQueue* workQueue = nullptr);

// Solves A * x = b for an SPD scalar CSR matrix using spherical geometric multigrid V-cycle PCG with fixed-chunk
// Highway SIMD dot products and 1T == NT bitwise determinism. When rebuildHierarchy is false and a cached hierarchy
// already matches matrixView.cellCount, refreshes finest inverse diagonals in-place (preserving strict SPD) and reuses
// the coarse hierarchy. Returns the number of PCG iterations executed.
[[nodiscard]] std::uint32_t solveScalarMultigridConjugateGradient(
    const ScalarMatrixView& matrixView, std::uint32_t subdivisionLevel, std::span<const double> rightHandSide,
    std::span<double> solutionInOut, double relativeResidualTolerance, std::uint32_t maximumIterations,
    bool rebuildHierarchy, ScalarConjugateGradientWorkspace& workspaceInOut, core::WorkQueue* workQueue = nullptr,
    bool initialSolutionIsZero = false, bool diagonalChanged = true);

} // namespace derivean::simulation::sphericalMultigrid
