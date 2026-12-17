#pragma once

#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

inline constexpr std::uint32_t parallelBlockSmoothingCellThreshold = 16384U;

void runBlockGaussSeidelSweep(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                              std::span<float> solution, bool reverse) noexcept;

void applyBlockPreSmooth(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                         std::span<float> solution, core::WorkQueue* workQueue);

void applyBlockPostSmooth(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                          std::vector<float>& solutionInOut, std::vector<float>& scratchInOut,
                          core::WorkQueue* workQueue);

// Fused finest-level post-smooth writing scaled double output directly to solutionOut with zero copy barrier.
void applyBlockPostSmoothAndUnscaleToDouble(const ScaledFloatTangentBlockMatrix& matrix,
                                            std::span<const float> rightHandSide,
                                            std::span<const float> currentSolution, double outputScale,
                                            std::span<double> solutionOut, core::WorkQueue* workQueue);

void computeBlockResidual(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                          std::span<const float> solution, std::span<float> residualOut, core::WorkQueue* workQueue);

} // namespace derivean::simulation::sphericalMultigrid
