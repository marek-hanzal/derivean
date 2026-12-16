#pragma once

#include "spherical-multigrid/schema/ScalarMultigridOperator.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

// Builds a strictly symmetric SPD Galerkin coarse hierarchy A_c = P^T A_f P over @world's cached Voronoi levels.
[[nodiscard]] std::expected<ScalarMultigridHierarchy, std::string> buildScalarMultigridHierarchy(
    const ScalarMatrixView& finestMatrix, std::uint32_t finestSubdivisionLevel, std::uint32_t coarseCycleCount = 2U,
    core::WorkQueue* workQueue = nullptr);

// Applies one strictly symmetric SPD multigrid cycle approximating A^{-1} * rightHandSide -> solutionOut.
void applyScalarMultigridPreconditioner(const ScalarMatrixView& finestMatrix, const ScalarMultigridHierarchy& hierarchy,
                                        std::span<const double> rightHandSide, std::span<double> solutionOut,
                                        ScalarMultigridWorkspace& workspace, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::sphericalMultigrid
