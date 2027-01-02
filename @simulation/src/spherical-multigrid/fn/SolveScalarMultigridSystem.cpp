#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "spherical-multigrid/fn/ScalarConjugateGradientKernelsInternal.hpp"
#include "spherical-multigrid/fn/SmoothScalarMultigridLevel.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

// Piecewise-constant 4:1 aggregation inflates smooth 2D Laplacian energy by ~2x per level while preserving the
// excess mass diagonal exactly (1.0x). Scaling only coarse Laplacian conductances by 0.5^depth yields an exact
// SPD coarse operator matching barycentric P1^T A P1 across both mass-dominated and Laplacian-dominated modes.
void rescaleTwoDimensionalCoarseLaplacianHierarchy(ScalarMultigridHierarchy& hierarchy) {
    if (hierarchy.coarseLevels.empty()) {
        return;
    }
    constexpr double perLevelLaplacianEnergyFactor = 0.5;
    const std::size_t coarseCount = hierarchy.coarseLevels.size();
    double levelConductanceScale = perLevelLaplacianEnergyFactor;
    for (std::size_t levelIndex = coarseCount; levelIndex-- > 0U;) {
        auto& level = hierarchy.coarseLevels[levelIndex];
        for (std::size_t row = 0U; row < level.cellCount; ++row) {
            const std::size_t rowBegin = level.rowOffsets[row];
            const std::size_t rowEnd = level.rowOffsets[row + 1U];
            double originalOffDiagonalSum = 0.0;
            for (std::size_t slot = rowBegin; slot < rowEnd; ++slot) {
                originalOffDiagonalSum += level.neighborConductances[slot];
                level.neighborConductances[slot] *= levelConductanceScale;
            }
            const double massDiagonal = std::max(0.0, level.diagonalEntries[row] - originalOffDiagonalSum);
            const double updatedDiagonal = massDiagonal + levelConductanceScale * originalOffDiagonalSum;
            level.diagonalEntries[row] = updatedDiagonal;
            level.inverseDiagonalEntries[row] = (updatedDiagonal > 0.0) ? (1.0 / updatedDiagonal) : 0.0;
        }
        levelConductanceScale *= perLevelLaplacianEnergyFactor;
    }
    detail::factorCoarsestScalarHierarchyCholesky(hierarchy);
}

} // namespace

std::uint32_t solveScalarMultigridConjugateGradient(const ScalarMatrixView& matrixView, std::uint32_t subdivisionLevel,
                                                    std::span<const double> rightHandSide,
                                                    std::span<double> solutionInOut, double relativeResidualTolerance,
                                                    std::uint32_t maximumIterations, bool rebuildHierarchy,
                                                    ScalarConjugateGradientWorkspace& workspaceInOut,
                                                    core::WorkQueue* workQueue, bool initialSolutionIsZero,
                                                    bool diagonalChanged) {
    const std::size_t count = matrixView.cellCount;
    if (count == 0U || rightHandSide.size() != count || solutionInOut.size() != count) {
        return 0U;
    }

    scratchMemory::ScopedPooledVector<double> residualScratch(count);
    scratchMemory::ScopedPooledVector<double> preconditionedScratch(count);
    scratchMemory::ScopedPooledVector<double> searchDirectionScratch(count);
    scratchMemory::ScopedPooledVector<double> matrixProductScratch(count);
    auto& residual = residualScratch.get();
    auto& preconditioned = preconditionedScratch.get();
    auto& searchDirection = searchDirectionScratch.get();
    auto& matrixProduct = matrixProductScratch.get();
    residual.resize(count);
    preconditioned.resize(count);
    searchDirection.resize(count);
    matrixProduct.resize(count);
    auto& dotScratch = workspaceInOut.chunkDotSums;

    const double* rightHandSideData = rightHandSide.data();
    const double* productData = matrixProduct.data();
    double* residualData = residual.data();
    double rightHandSideNorm = 0.0;
    double initialResidualNorm = 0.0;
    if (initialSolutionIsZero) {
        std::copy(rightHandSide.begin(), rightHandSide.end(), residual.begin());
        rightHandSideNorm = std::sqrt(std::max(
            0.0, detail::computeDeterministicSimdDotProduct(rightHandSide, rightHandSide, dotScratch, workQueue)));
        initialResidualNorm = rightHandSideNorm;
    } else {
        multiplyScalarMatrix(matrixView, solutionInOut, matrixProduct, workQueue);
        detail::dispatchConjugateGradientChunks(
            count, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                for (std::size_t index = begin; index < end; ++index) {
                    residualData[index] = rightHandSideData[index] - productData[index];
                }
            });
        rightHandSideNorm = std::sqrt(std::max(
            0.0, detail::computeDeterministicSimdDotProduct(rightHandSide, rightHandSide, dotScratch, workQueue)));
        initialResidualNorm = std::sqrt(
            std::max(0.0, detail::computeDeterministicSimdDotProduct(residual, residual, dotScratch, workQueue)));
    }
    const double targetResidualNorm = relativeResidualTolerance * rightHandSideNorm;
    if (!(rightHandSideNorm > 0.0) || initialResidualNorm <= targetResidualNorm) {
        return 0U;
    }

    const bool hasMatchingHierarchy = workspaceInOut.multigridHierarchy.has_value() &&
                                      workspaceInOut.multigridHierarchy->finestInverseDiagonalEntries.size() == count;
    if (subdivisionLevel >= 2U) {
        if (rebuildHierarchy || !hasMatchingHierarchy) {
            auto builtHierarchy = buildScalarMultigridHierarchy(matrixView, subdivisionLevel, 1U, workQueue);
            if (builtHierarchy) {
                rescaleTwoDimensionalCoarseLaplacianHierarchy(*builtHierarchy);
                workspaceInOut.multigridHierarchy = std::move(*builtHierarchy);
            } else {
                workspaceInOut.multigridHierarchy.reset();
            }
        } else if (diagonalChanged) {
            refreshScalarMultigridFinestInverseDiagonals(matrixView, *workspaceInOut.multigridHierarchy, workQueue);
        }
    } else {
        workspaceInOut.multigridHierarchy.reset();
    }

    thread_local scratchMemory::ManagedThreadLocalScratch<ScalarMultigridWorkspace> sharedMultigridWorkspaceScratch{};
    ScalarMultigridWorkspace& sharedMultigridWorkspace = sharedMultigridWorkspaceScratch.get();
    scratchMemory::ScopedPooledWorkspace<ScalarMultigridWorkspace> pooledMultigridWorkspace(sharedMultigridWorkspace,
                                                                                            count);

    const auto applyPreconditionerAndDot = [&](std::span<const double> input, std::span<double> output) -> double {
        if (workspaceInOut.multigridHierarchy) {
            return detail::applyScalarMultigridPreconditionerAndDotProduct(
                matrixView, *workspaceInOut.multigridHierarchy, input, output, sharedMultigridWorkspace, dotScratch,
                workQueue);
        }
        const double* diagonals = matrixView.diagonalEntries.data();
        const double* inputData = input.data();
        double* outputData = output.data();
        detail::dispatchConjugateGradientChunks(
            count, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                for (std::size_t index = begin; index < end; ++index) {
                    const double diagonal = diagonals[index];
                    outputData[index] = (diagonal > 0.0) ? (inputData[index] / diagonal) : 0.0;
                }
            });
        return detail::computeDeterministicSimdDotProduct(input, output, dotScratch, workQueue);
    };

    double residualDotPreconditioned = applyPreconditionerAndDot(residual, preconditioned);
    searchDirection = preconditioned;

    double* solutionData = solutionInOut.data();
    double* directionData = searchDirection.data();
    std::uint32_t completedIterations = 0U;

    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        if (!(residualDotPreconditioned > 0.0) || !std::isfinite(residualDotPreconditioned)) {
            break;
        }
        const double denominator = detail::multiplyScalarMatrixAndDotProduct(matrixView, searchDirection, matrixProduct,
                                                                             dotScratch, workQueue);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) {
            break;
        }
        const double stepLength = residualDotPreconditioned / denominator;
        const std::size_t chunkSize = detail::chooseConjugateGradientChunkSize(count);
        const std::size_t chunkCount = std::max<std::size_t>(1U, (count + chunkSize - 1U) / chunkSize);
        dotScratch.resize(chunkCount);
        detail::dispatchConjugateGradientChunks(
            count, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
                const highway::ScalableTag<double> doubleTag;
                const std::size_t laneCount = highway::Lanes(doubleTag);
                const auto stepVector = highway::Set(doubleTag, stepLength);
                auto normSquaredVector = highway::Zero(doubleTag);
                std::size_t index = begin;
                for (; index + laneCount <= end; index += laneCount) {
                    const auto nextSolution =
                        highway::MulAdd(stepVector, highway::LoadU(doubleTag, directionData + index),
                                        highway::LoadU(doubleTag, solutionData + index));
                    const auto nextResidual =
                        highway::NegMulAdd(stepVector, highway::LoadU(doubleTag, productData + index),
                                           highway::LoadU(doubleTag, residualData + index));
                    highway::StoreU(nextSolution, doubleTag, solutionData + index);
                    highway::StoreU(nextResidual, doubleTag, residualData + index);
                    normSquaredVector = highway::MulAdd(nextResidual, nextResidual, normSquaredVector);
                }
                double localNormSquared = highway::ReduceSum(doubleTag, normSquaredVector);
                for (; index < end; ++index) {
                    solutionData[index] += stepLength * directionData[index];
                    const double updatedResidual = residualData[index] - stepLength * productData[index];
                    residualData[index] = updatedResidual;
                    localNormSquared += updatedResidual * updatedResidual;
                }
                dotScratch[chunkIndex] = localNormSquared;
            });
        ++completedIterations;
        world::CompensatedSum residualNormSquaredSum{};
        for (double value : dotScratch) {
            world::accumulate(residualNormSquaredSum, value);
        }
        const double residualNorm = std::sqrt(std::max(0.0, world::combined(residualNormSquaredSum)));
        if (residualNorm <= targetResidualNorm) {
            break;
        }
        const double nextDot = applyPreconditionerAndDot(residual, preconditioned);
        if (!(nextDot > 0.0) || !std::isfinite(nextDot)) {
            break;
        }
        const double directionScale = nextDot / residualDotPreconditioned;
        updateConjugateGradientSearchDirection(preconditioned, directionScale, searchDirection, workQueue);
        residualDotPreconditioned = nextDot;
    }
    return completedIterations;
}

} // namespace derivean::simulation::sphericalMultigrid
