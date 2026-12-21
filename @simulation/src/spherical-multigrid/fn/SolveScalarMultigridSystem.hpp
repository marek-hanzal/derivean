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

// Reusable scratch workspace and cached multigrid hierarchy for multi-iteration active-set scalar PCG solves.
struct ScalarConjugateGradientWorkspace {
    std::vector<double> residual;
    std::vector<double> preconditioned;
    std::vector<double> searchDirection;
    std::vector<double> matrixProduct;
    std::vector<double> chunkDotSums;
    std::optional<ScalarMultigridHierarchy> multigridHierarchy;
    ScalarMultigridWorkspace multigridWorkspace;
};

// Updates searchDirectionInOut = preconditionedResidual + directionScale * searchDirectionInOut using Highway SIMD.
void updateConjugateGradientSearchDirection(std::span<const double> preconditionedResidual, double directionScale,
                                            std::span<double> searchDirectionInOut,
                                            core::WorkQueue* workQueue = nullptr);

// Counts active non-zero edge signs and differences against previous and hierarchy-build snapshots in parallel.
struct ActiveSetSignTransitionCounts {
    std::size_t activeEdgeCount = 0U;
    std::size_t changedFromPreviousCount = 0U;
    std::size_t changedFromHierarchyCount = 0U;
};

[[nodiscard]] ActiveSetSignTransitionCounts summarizeActiveSetSignTransition(
    std::span<const std::int8_t> currentSigns, std::span<const std::int8_t> previousSigns,
    std::span<const std::int8_t> hierarchyBuiltSigns, core::WorkQueue* workQueue = nullptr);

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
