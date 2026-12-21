// Cohesive deterministic parallel scalar SPD multigrid-PCG solver and active-set helpers (283 lines): fixed-chunk
// Google Highway SIMD dot products, fused solution/residual updates, and frozen-hierarchy reuse (docs/credits.md).
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "spherical-multigrid/fn/SmoothScalarMultigridLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::sphericalMultigrid {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

constexpr std::size_t parallelConjugateGradientCellThreshold = 4096U;

[[nodiscard]] constexpr std::size_t chooseConjugateGradientChunkSize(std::size_t count) noexcept {
    return count >= 16384U ? 1281U : 2048U;
}

template <typename Callback>
void dispatchConjugateGradientChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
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
                                                        std::vector<double>& chunkSums, core::WorkQueue* workQueue) {
    const std::size_t count = left.size();
    const std::size_t chunkSize = chooseConjugateGradientChunkSize(count);
    const std::size_t chunkCount = std::max<std::size_t>(1U, (count + chunkSize - 1U) / chunkSize);
    chunkSums.resize(chunkCount);
    const double* leftData = left.data();
    const double* rightData = right.data();
    dispatchConjugateGradientChunks(
        count, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            auto vectorSum = highway::Zero(doubleTag);
            std::size_t index = begin;
            for (; index + laneCount <= end; index += laneCount) {
                vectorSum = highway::MulAdd(highway::LoadU(doubleTag, leftData + index),
                                            highway::LoadU(doubleTag, rightData + index), vectorSum);
            }
            double localSum = highway::ReduceSum(doubleTag, vectorSum);
            for (; index < end; ++index) {
                localSum += leftData[index] * rightData[index];
            }
            chunkSums[chunkIndex] = localSum;
        });
    world::CompensatedSum totalSum{};
    for (double value : chunkSums) {
        world::accumulate(totalSum, value);
    }
    return world::combined(totalSum);
}

} // namespace

void updateConjugateGradientSearchDirection(std::span<const double> preconditionedResidual, double directionScale,
                                            std::span<double> searchDirectionInOut, core::WorkQueue* workQueue) {
    const std::size_t count = searchDirectionInOut.size();
    const double* preconditionedData = preconditionedResidual.data();
    double* directionData = searchDirectionInOut.data();
    dispatchConjugateGradientChunks(
        count, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto scaleVector = highway::Set(doubleTag, directionScale);
            std::size_t index = begin;
            for (; index + laneCount <= end; index += laneCount) {
                const auto nextDirection =
                    highway::MulAdd(scaleVector, highway::LoadU(doubleTag, directionData + index),
                                    highway::LoadU(doubleTag, preconditionedData + index));
                highway::StoreU(nextDirection, doubleTag, directionData + index);
            }
            for (; index < end; ++index) {
                directionData[index] = preconditionedData[index] + directionScale * directionData[index];
            }
        });
}

ActiveSetSignTransitionCounts summarizeActiveSetSignTransition(std::span<const std::int8_t> currentSigns,
                                                               std::span<const std::int8_t> previousSigns,
                                                               std::span<const std::int8_t> hierarchyBuiltSigns,
                                                               core::WorkQueue* workQueue) {
    const std::size_t edgeCount = currentSigns.size();
    const std::size_t chunkSize = chooseConjugateGradientChunkSize(edgeCount);
    const std::size_t chunkCount = std::max<std::size_t>(1U, (edgeCount + chunkSize - 1U) / chunkSize);
    std::vector<ActiveSetSignTransitionCounts> chunkCounts(chunkCount);
    const std::int8_t* currentData = currentSigns.data();
    const std::int8_t* previousData = previousSigns.data();
    const std::int8_t* hierarchyData = hierarchyBuiltSigns.data();
    dispatchConjugateGradientChunks(edgeCount, workQueue,
                                    [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
                                        ActiveSetSignTransitionCounts local{};
                                        for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
                                            const std::int8_t sign = currentData[edgeIndex];
                                            if (sign != 0) {
                                                ++local.activeEdgeCount;
                                            }
                                            if (sign != previousData[edgeIndex]) {
                                                ++local.changedFromPreviousCount;
                                            }
                                            if (sign != hierarchyData[edgeIndex]) {
                                                ++local.changedFromHierarchyCount;
                                            }
                                        }
                                        chunkCounts[chunkIndex] = local;
                                    });
    ActiveSetSignTransitionCounts totals{};
    for (const auto& local : chunkCounts) {
        totals.activeEdgeCount += local.activeEdgeCount;
        totals.changedFromPreviousCount += local.changedFromPreviousCount;
        totals.changedFromHierarchyCount += local.changedFromHierarchyCount;
    }
    return totals;
}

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

    workspaceInOut.residual.resize(count);
    workspaceInOut.preconditioned.resize(count);
    workspaceInOut.searchDirection.resize(count);
    workspaceInOut.matrixProduct.resize(count);

    auto& residual = workspaceInOut.residual;
    auto& preconditioned = workspaceInOut.preconditioned;
    auto& searchDirection = workspaceInOut.searchDirection;
    auto& matrixProduct = workspaceInOut.matrixProduct;
    auto& dotScratch = workspaceInOut.chunkDotSums;

    const double* rightHandSideData = rightHandSide.data();
    const double* productData = matrixProduct.data();
    double* residualData = residual.data();
    double rightHandSideNorm = 0.0;
    double initialResidualNorm = 0.0;
    if (initialSolutionIsZero) {
        std::copy(rightHandSide.begin(), rightHandSide.end(), residual.begin());
        rightHandSideNorm = std::sqrt(
            std::max(0.0, computeDeterministicSimdDotProduct(rightHandSide, rightHandSide, dotScratch, workQueue)));
        initialResidualNorm = rightHandSideNorm;
    } else {
        multiplyScalarMatrix(matrixView, solutionInOut, matrixProduct, workQueue);
        dispatchConjugateGradientChunks(count, workQueue,
                                        [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                                            for (std::size_t index = begin; index < end; ++index) {
                                                residualData[index] = rightHandSideData[index] - productData[index];
                                            }
                                        });
        rightHandSideNorm = std::sqrt(
            std::max(0.0, computeDeterministicSimdDotProduct(rightHandSide, rightHandSide, dotScratch, workQueue)));
        initialResidualNorm =
            std::sqrt(std::max(0.0, computeDeterministicSimdDotProduct(residual, residual, dotScratch, workQueue)));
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

    const auto applyPreconditioner = [&](std::span<const double> input, std::span<double> output) {
        if (workspaceInOut.multigridHierarchy) {
            applyScalarMultigridPreconditioner(matrixView, *workspaceInOut.multigridHierarchy, input, output,
                                               workspaceInOut.multigridWorkspace, workQueue);
            return;
        }
        const double* diagonals = matrixView.diagonalEntries.data();
        const double* inputData = input.data();
        double* outputData = output.data();
        dispatchConjugateGradientChunks(
            count, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                for (std::size_t index = begin; index < end; ++index) {
                    const double diagonal = diagonals[index];
                    outputData[index] = (diagonal > 0.0) ? (inputData[index] / diagonal) : 0.0;
                }
            });
    };

    applyPreconditioner(residual, preconditioned);
    searchDirection = preconditioned;
    double residualDotPreconditioned =
        computeDeterministicSimdDotProduct(residual, preconditioned, dotScratch, workQueue);

    double* solutionData = solutionInOut.data();
    double* directionData = searchDirection.data();
    std::uint32_t completedIterations = 0U;

    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        if (!(residualDotPreconditioned > 0.0) || !std::isfinite(residualDotPreconditioned)) {
            break;
        }
        multiplyScalarMatrix(matrixView, searchDirection, matrixProduct, workQueue);
        const double denominator =
            computeDeterministicSimdDotProduct(searchDirection, matrixProduct, dotScratch, workQueue);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) {
            break;
        }
        const double stepLength = residualDotPreconditioned / denominator;
        const std::size_t chunkSize = chooseConjugateGradientChunkSize(count);
        const std::size_t chunkCount = std::max<std::size_t>(1U, (count + chunkSize - 1U) / chunkSize);
        dotScratch.resize(chunkCount);
        dispatchConjugateGradientChunks(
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
        applyPreconditioner(residual, preconditioned);
        const double nextDot = computeDeterministicSimdDotProduct(residual, preconditioned, dotScratch, workQueue);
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
