#pragma once

#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

inline constexpr std::size_t parallelScalarSmoothingCellThreshold = 4096U;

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

} // namespace derivean::simulation::sphericalMultigrid
