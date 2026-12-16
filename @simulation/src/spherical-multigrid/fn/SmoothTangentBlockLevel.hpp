#pragma once

#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

inline constexpr std::uint32_t parallelBlockSmoothingCellThreshold = 16384U;

void runBlockGaussSeidelSweep(const TangentBlockMatrixView& matrix, std::span<const Block2x2> inverseDiagonalBlocks,
                              std::span<const double> rightHandSide, std::span<double> solution, bool reverse) noexcept;

void applyBlockPreSmooth(const TangentBlockMatrixView& matrix, std::span<const Block2x2> inverseDiagonalBlocks,
                         std::span<const double> rightHandSide, std::span<double> solution,
                         std::vector<double>& scratch, core::WorkQueue* workQueue);

void applyBlockPostSmooth(const TangentBlockMatrixView& matrix, std::span<const Block2x2> inverseDiagonalBlocks,
                          std::span<const double> rightHandSide, std::span<double> solution,
                          std::vector<double>& scratch, core::WorkQueue* workQueue);

void computeBlockResidual(const TangentBlockMatrixView& matrix, std::span<const double> rightHandSide,
                          std::span<const double> solution, std::span<double> residualOut, core::WorkQueue* workQueue);

} // namespace derivean::simulation::sphericalMultigrid
