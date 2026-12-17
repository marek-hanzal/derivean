#pragma once

#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

inline constexpr std::size_t parallelScalarSmoothingCellThreshold = 16384U;

void runScalarGaussSeidelSweep(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                               std::span<const double> rightHandSide, std::span<double> solution,
                               bool reverse) noexcept;

void applyScalarPreSmooth(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                          std::span<const double> rightHandSide, std::span<double> solution,
                          std::vector<double>& scratch, core::WorkQueue* workQueue);

void applyScalarPostSmooth(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                           std::span<const double> rightHandSide, std::span<double> solution,
                           std::vector<double>& scratch, core::WorkQueue* workQueue);

void computeScalarResidual(const ScalarMatrixView& matrix, std::span<const double> rightHandSide,
                           std::span<const double> solution, std::span<double> residualOut, core::WorkQueue* workQueue);

// Computes y = A * x for a symmetric scalar CSR matrix view (parallelized when cellCount >= threshold).
void multiplyScalarMatrix(const ScalarMatrixView& matrix, std::span<const double> input, std::span<double> output,
                          core::WorkQueue* workQueue = nullptr);

// Refreshes finestInverseDiagonalEntries = 1 / diagonalEntries in place so reusing a frozen coarse hierarchy
// against an updated active-set finest matrix remains strictly SPD.
void refreshScalarMultigridFinestInverseDiagonals(const ScalarMatrixView& finestMatrix,
                                                  ScalarMultigridHierarchy& hierarchyInOut,
                                                  core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::sphericalMultigrid
