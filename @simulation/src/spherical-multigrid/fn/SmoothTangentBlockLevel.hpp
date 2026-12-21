#pragma once

#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

inline constexpr std::uint32_t parallelBlockSmoothingCellThreshold = 4096U;

void runBlockGaussSeidelSweep(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                              std::span<float> solution, bool reverse) noexcept;

void applyBlockPreSmooth(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                         std::span<float> solution, core::WorkQueue* workQueue, float dampingFactor = 0.55F);

void applyBlockPostSmooth(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                          std::vector<float>& solutionInOut, std::vector<float>& scratchInOut,
                          core::WorkQueue* workQueue, float dampingFactor = 0.55F);

// Fused finest-level post-smooth writing scaled double output directly to solutionOut with zero copy barrier, and
// optionally accumulating chunked deterministic CompensatedSum inner product <residualForInnerProduct, solutionOut>.
void applyBlockPostSmoothAndUnscaleToDouble(const ScaledFloatTangentBlockMatrix& matrix,
                                            std::span<const float> rightHandSide,
                                            std::span<const float> currentSolution, double outputScale,
                                            std::span<double> solutionOut, core::WorkQueue* workQueue,
                                            float dampingFactor = 0.55F,
                                            std::span<const double> residualForInnerProduct = {},
                                            std::vector<double>* chunkInnerProductSumsOut = nullptr);

void computeBlockResidual(const ScaledFloatTangentBlockMatrix& matrix, std::span<const float> rightHandSide,
                          std::span<const float> solution, std::span<float> residualOut, core::WorkQueue* workQueue);

// Fused fine residual + SO(2)-rotated restriction + optional coarse parallel pre-smooth (zero-init) in a single
// WorkQueue barrier, eliminating intermediate residual buffers and 1-2 extra barriers per multigrid level.
void computeResidualRestrictAndPreSmooth(const ScaledFloatTangentBlockMatrix& fineMatrix,
                                         std::span<const float> fineRightHandSide, std::span<const float> fineSolution,
                                         const SphericalHierarchyTransfer& transfer,
                                         const ScaledFloatTangentBlockMatrix& coarseMatrix,
                                         std::span<float> coarseRightHandSideOut, std::span<float> coarseSolutionOut,
                                         bool applyParallelCoarsePreSmooth, float coarseDampingFactor,
                                         core::WorkQueue* workQueue);

} // namespace derivean::simulation::sphericalMultigrid
