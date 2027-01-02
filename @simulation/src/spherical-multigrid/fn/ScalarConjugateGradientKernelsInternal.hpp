#pragma once

#include "spherical-multigrid/schema/ScalarMultigridOperator.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {

inline constexpr std::size_t parallelConjugateGradientCellThreshold = 4096U;
inline constexpr double fusedScalarJacobiDampingFactor = 0.75;

[[nodiscard]] constexpr std::size_t chooseConjugateGradientChunkSize(std::size_t count) noexcept {
    return count >= 16384U ? 1281U : (count >= 8192U ? 1024U : 2048U);
}

template <typename Callback>
inline void dispatchConjugateGradientChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkSize = chooseConjugateGradientChunkSize(count);
    const std::size_t chunkCount = std::max<std::size_t>(1U, (count + chunkSize - 1U) / chunkSize);
    if (workQueue != nullptr && count >= parallelConjugateGradientCellThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * chunkSize;
            const std::size_t end = std::min(begin + chunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * chunkSize;
            const std::size_t end = std::min(begin + chunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

[[nodiscard]] double computeDeterministicSimdDotProduct(std::span<const double> left, std::span<const double> right,
                                                        std::vector<double>& chunkSums, core::WorkQueue* workQueue);

// Computes output = matrix * input and returns the deterministic inner product <input, output> in one pass.
[[nodiscard]] double multiplyScalarMatrixAndDotProduct(const ScalarMatrixView& matrix, std::span<const double> input,
                                                       std::span<double> output, std::vector<double>& chunkSums,
                                                       core::WorkQueue* workQueue);

// Fuses one damped-Jacobi pre-smooth sweep from zero initial guess with exact residual computation in one pass.
void applyFusedScalarPreSmoothAndResidual(const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals,
                                          std::span<const double> rightHandSide, std::span<double> solutionOut,
                                          std::span<double> residualOut, core::WorkQueue* workQueue);

// Fuses one damped-Jacobi post-smooth sweep with the deterministic inner product <rightHandSide, smoothedSolution>.
[[nodiscard]] double applyFusedScalarPostSmoothAndDotProduct(
    const ScalarMatrixView& matrix, std::span<const double> inverseDiagonals, std::span<const double> rightHandSide,
    std::span<const double> currentSolution, std::span<double> smoothedSolutionOut, std::vector<double>& chunkSums,
    core::WorkQueue* workQueue);

// Applies the SPD scalar V-cycle preconditioner and returns the deterministic inner product <rightHandSide, solution>.
[[nodiscard]] double applyScalarMultigridPreconditionerAndDotProduct(
    const ScalarMatrixView& finestMatrix, const ScalarMultigridHierarchy& hierarchy,
    std::span<const double> rightHandSide, std::span<double> solutionOut, ScalarMultigridWorkspace& workspace,
    std::vector<double>& chunkDotSums, core::WorkQueue* workQueue);

// Factors the coarsest level of a scalar multigrid hierarchy with dense Cholesky decomposition.
void factorCoarsestScalarHierarchyCholesky(ScalarMultigridHierarchy& hierarchy);

// Builds or updates in-place a strictly SPD geometric 2D spherical Voronoi multigrid hierarchy with cached sorted
// 5/6-neighbor coarse Laplacians and barycentric P1^T restricted cell masses for screened Helmholtz operators.
void rebuildGeometricScalarHelmholtzHierarchyInto(const ScalarMatrixView& finestMatrix,
                                                  std::uint32_t finestSubdivisionLevel, double lengthSquared,
                                                  std::span<const double> finestCellMassWeights,
                                                  ScalarMultigridHierarchy& hierarchyInOut,
                                                  core::WorkQueue* workQueue = nullptr);

[[nodiscard]] ScalarMultigridHierarchy buildGeometricScalarHelmholtzHierarchy(
    const ScalarMatrixView& finestMatrix, std::uint32_t finestSubdivisionLevel, double lengthSquared,
    std::span<const double> finestCellMassWeights, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::sphericalMultigrid::detail
