#pragma once

#include "spherical-multigrid/schema/ScalarMultigridOperator.hpp"
#include "thermal-evolution/schema/ConductanceNetwork.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

// Reusable scratch buffers for deterministic Jacobi / geometric-multigrid preconditioned Conjugate Gradient solves.
struct LinearSolverWorkspace {
    std::vector<double> systemDiagonal;
    std::vector<double> inverseDiagonal;
    std::vector<double> residual;
    std::vector<double> preconditionedResidual;
    std::vector<double> searchDirection;
    std::vector<double> matrixProduct;
    std::vector<double> dotBlockSums;
    sphericalMultigrid::ScalarMultigridWorkspace multigridWorkspace;
};

// Solves the strictly diagonally dominant SPD thermal Jacobian system
//   (diag(diagonalBaseTerms) + substepSeconds * L) * solution = rightHandSide
// using deterministic Jacobi-preconditioned Conjugate Gradient (Hestenes & Stiefel 1952)
// with fixed cell-index order Neumaier compensated inner products for bitwise replay determinism.
[[nodiscard]] std::expected<void, std::string> solveLinearThermalSystem(
    const ConductanceNetwork& network, std::span<const double> diagonalBaseTerms, double substepSeconds,
    std::span<const double> rightHandSide, double relativeTolerance, std::uint32_t maximumIterations,
    LinearSolverWorkspace& workspace, std::vector<double>& solutionOut, std::uint32_t& iterationsOut,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
