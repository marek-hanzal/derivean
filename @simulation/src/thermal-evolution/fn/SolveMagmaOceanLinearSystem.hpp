#pragma once

#include "thermal-evolution/fn/EvaluateMagmaOceanTransport.hpp"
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

// Reusable scratch buffers for exact non-symmetric magma-ocean Jacobian linear solves.
struct MagmaOceanLinearSolverWorkspace {
    std::vector<double> columnLowerCouplings;
    std::vector<double> columnUpperMultipliers;
    std::vector<double> columnInversePivots;
    std::vector<double> columnCoreMultipliers;
    std::vector<double> columnSchurDiagonals;
    std::vector<double> columnReducedCoreRightHandSides;
    std::vector<double> columnReducedRightHandSides;
    std::vector<double> residual;
    std::vector<double> shadowResidual;
    std::vector<double> searchDirection;
    std::vector<double> preconditionedSearchDirection;
    std::vector<double> matrixTimesDirection;
    std::vector<double> intermediateResidual;
    std::vector<double> preconditionedIntermediateResidual;
    std::vector<double> matrixTimesIntermediate;
    std::vector<double> dotBlockSums;
};

// Solves the exact non-symmetric Backward Euler Newton Jacobian J * deltaT = rightHandSide when turbulent radial
// magma-ocean transport is active, using right-preconditioned BiCGSTAB preconditioned by an exact cancellation-free
// column-tridiagonal + central-core Schur complement M-matrix factorization (exact 1T == NT bitwise determinism).
[[nodiscard]] std::expected<void, std::string> solveMagmaOceanLinearThermalSystem(
    const ConductanceNetwork& network, std::span<const double> diagonalBaseTerms,
    std::span<const MagmaOceanInterfaceFlux> magmaOceanFluxes, double substepSeconds,
    std::span<const double> rightHandSide, double relativeTolerance, std::uint32_t maximumIterations,
    MagmaOceanLinearSolverWorkspace& workspace, std::vector<double>& solutionOut, std::uint32_t& iterationsOut,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
