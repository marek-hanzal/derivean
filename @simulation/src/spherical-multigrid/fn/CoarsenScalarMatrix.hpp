#pragma once

#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include <expected>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

// Computes Galerkin-coarsened SPD scalar operator P^T A P over one spherical 4-ary transfer level.
[[nodiscard]] std::expected<ScalarMultigridLevel, std::string> coarsenScalarLevel(
    const ScalarMatrixView& fineMatrix, const SphericalHierarchyTransfer& transfer,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::sphericalMultigrid
