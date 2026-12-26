#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"

#include "column-climate/fn/ApplySparseVoronoiMultigridCycle.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnClimate {

SparseVoronoiSolveResult solveSparseVoronoiLinearSystem(const SparseVoronoiLinearSystem& linearSystem,
                                                        std::vector<double>& solution,
                                                        SparseVoronoiSolverWorkspace& workspace,
                                                        bool warmStartFromSolution, core::WorkQueue* workQueue,
                                                        double relativeTolerance, std::uint32_t maximumIterations,
                                                        SparseVoronoiMultigridHierarchy* multigridHierarchy) {
    SparseVoronoiSolveResult result{};
    const std::size_t cellCount = linearSystem.rows.size();
    if (cellCount == 0U || linearSystem.rightHandSide.size() != cellCount) {
        solution.clear();
        result.converged = true;
        return result;
    }

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    core::WorkQueue* activeWorkQueue =
        (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells) ? workQueue : nullptr;
    detail::resizeSolverWorkspace(workspace, cellCount, chunkCount);
    const bool useWarmStart = warmStartFromSolution && (solution.size() == cellCount);
    if (!useWarmStart) {
        solution.assign(cellCount, 0.0);
    }

    const double rightHandSideNormSquared = detail::prepareDiagonalAndRightHandSideNormSquared(
        linearSystem, workspace, chunkSize, activeWorkQueue, !useWarmStart);
    if (!std::isfinite(rightHandSideNormSquared)) {
        std::fill(solution.begin(), solution.end(), 0.0);
        result.converged = false;
        return result;
    }
    if (!(rightHandSideNormSquared > 0.0)) {
        std::fill(solution.begin(), solution.end(), 0.0);
        result.converged = true;
        return result;
    }

    const double rightHandSideNorm = std::sqrt(rightHandSideNormSquared);
    const double clampedTolerance = std::max(relativeTolerance, 1.0e-14);
    const double toleranceNormSquared = clampedTolerance * clampedTolerance * rightHandSideNormSquared;
    const double scaledBreakdownFloor = detail::relativeBreakdownTolerance * rightHandSideNormSquared;

    double residualNormSquared =
        useWarmStart
            ? detail::computeExactResidualNormSquared(linearSystem, solution, workspace, chunkSize, activeWorkQueue)
            : rightHandSideNormSquared;
    if (useWarmStart && (!std::isfinite(residualNormSquared) || residualNormSquared >= rightHandSideNormSquared)) {
        std::fill(solution.begin(), solution.end(), 0.0);
        std::copy(linearSystem.rightHandSide.begin(), linearSystem.rightHandSide.end(), workspace.residual.begin());
        residualNormSquared = rightHandSideNormSquared;
    }
    result.initialResidualNorm = std::sqrt(std::max(residualNormSquared, 0.0));
    if (residualNormSquared <= toleranceNormSquared) {
        result.finalResidualNorm = result.initialResidualNorm;
        result.relativeResidual = result.finalResidualNorm / rightHandSideNorm;
        result.converged = true;
        return result;
    }

    const bool useMultigrid = (multigridHierarchy != nullptr) && multigridHierarchy->topologyReady &&
                              !multigridHierarchy->coarseLevels.empty();
    const double* inverseDiagonal = workspace.inverseDiagonal.data();
    double* residualData = workspace.residual.data();
    double* shadowData = workspace.shadowResidual.data();
    double* searchData = workspace.searchDirection.data();
    double* preconditionedDirection = workspace.preconditionedDirection.data();
    double* matrixTimesDirection = workspace.matrixTimesDirection.data();
    double* intermediateResidual = workspace.intermediateResidual.data();
    double* preconditionedIntermediate = workspace.preconditionedIntermediate.data();
    double* matrixTimesIntermediate = workspace.matrixTimesIntermediate.data();
    double* chunkPrimary = workspace.chunkPrimarySums.data();
    double* chunkSecondary = workspace.chunkSecondarySums.data();

    const auto applyMultigridIfActive = [&](std::span<const double> inputVector, std::span<double> outputVector) {
        if (useMultigrid) {
            applySparseVoronoiMultigridCycle(linearSystem, *multigridHierarchy, workspace.inverseDiagonal, inputVector,
                                             outputVector, chunkSize, activeWorkQueue);
        }
    };

    double previousShadowDot = detail::initializeBiConjugateRestart(workspace, cellCount, chunkSize, activeWorkQueue);
    applyMultigridIfActive(workspace.searchDirection, workspace.preconditionedDirection);

    auto restartWithJacobi = [&]() {
        detail::applyDampedJacobiSweep(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
        detail::applyDampedJacobiSweep(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
        residualNormSquared =
            detail::computeExactResidualNormSquared(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
        previousShadowDot = detail::initializeBiConjugateRestart(workspace, cellCount, chunkSize, activeWorkQueue);
        applyMultigridIfActive(workspace.searchDirection, workspace.preconditionedDirection);
    };

    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        result.iterations = iteration + 1U;
        const double sigmaDenominator =
            detail::applyPreconditionedActionAndShadowDot(linearSystem, workspace, chunkSize, activeWorkQueue);
        if (!std::isfinite(sigmaDenominator) || std::abs(sigmaDenominator) <= scaledBreakdownFloor ||
            !std::isfinite(previousShadowDot) || std::abs(previousShadowDot) <= scaledBreakdownFloor) {
            restartWithJacobi();
            if (residualNormSquared <= toleranceNormSquared) {
                break;
            }
            continue;
        }

        const double stepAlpha = previousShadowDot / sigmaDenominator;
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, activeWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localIntermediateNorm{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double value = residualData[cellIndex] - stepAlpha * matrixTimesDirection[cellIndex];
                    intermediateResidual[cellIndex] = value;
                    if (!useMultigrid) {
                        preconditionedIntermediate[cellIndex] = inverseDiagonal[cellIndex] * value;
                    }
                    world::accumulate(localIntermediateNorm, value * value);
                }
                chunkPrimary[chunkIndex] = world::combined(localIntermediateNorm);
            });

        const double intermediateNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
        if (intermediateNormSquared <= toleranceNormSquared) {
            double* solutionData = solution.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, activeWorkQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        solutionData[cellIndex] += stepAlpha * preconditionedDirection[cellIndex];
                    }
                });
            break;
        }
        applyMultigridIfActive(workspace.intermediateResidual, workspace.preconditionedIntermediate);

        double omegaNumerator = 0.0;
        double omegaDenominator = 0.0;
        detail::applyPreconditionedActionAndOmegaDots(linearSystem, workspace, chunkSize, activeWorkQueue,
                                                      omegaNumerator, omegaDenominator);
        if (!std::isfinite(omegaDenominator) || omegaDenominator <= scaledBreakdownFloor) {
            restartWithJacobi();
            if (residualNormSquared <= toleranceNormSquared) {
                break;
            }
            continue;
        }

        const double stabilizationOmega = omegaNumerator / omegaDenominator;
        double* solutionData = solution.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, activeWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localResidualNorm{};
                world::CompensatedSum localNextShadowDot{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    solutionData[cellIndex] += stepAlpha * preconditionedDirection[cellIndex] +
                                               stabilizationOmega * preconditionedIntermediate[cellIndex];
                    const double updatedResidual =
                        intermediateResidual[cellIndex] - stabilizationOmega * matrixTimesIntermediate[cellIndex];
                    residualData[cellIndex] = updatedResidual;
                    world::accumulate(localResidualNorm, updatedResidual * updatedResidual);
                    world::accumulate(localNextShadowDot, shadowData[cellIndex] * updatedResidual);
                }
                chunkPrimary[chunkIndex] = world::combined(localResidualNorm);
                chunkSecondary[chunkIndex] = world::combined(localNextShadowDot);
            });

        residualNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
        if (residualNormSquared <= toleranceNormSquared) {
            break;
        }

        const double nextShadowDot = planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
        if (!std::isfinite(stabilizationOmega) || std::abs(stabilizationOmega) <= detail::relativeBreakdownTolerance ||
            !std::isfinite(nextShadowDot) || std::abs(nextShadowDot) <= scaledBreakdownFloor) {
            restartWithJacobi();
            if (residualNormSquared <= toleranceNormSquared) {
                break;
            }
            continue;
        }

        const double conjugateBeta = (nextShadowDot / previousShadowDot) * (stepAlpha / stabilizationOmega);
        previousShadowDot = nextShadowDot;
        core::WorkQueue* searchUpdateQueue = (cellCount >= 16384U) ? activeWorkQueue : nullptr;
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, searchUpdateQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double updatedSearch =
                        residualData[cellIndex] +
                        conjugateBeta * (searchData[cellIndex] - stabilizationOmega * matrixTimesDirection[cellIndex]);
                    searchData[cellIndex] = updatedSearch;
                    if (!useMultigrid) {
                        preconditionedDirection[cellIndex] = inverseDiagonal[cellIndex] * updatedSearch;
                    }
                }
            });
        applyMultigridIfActive(workspace.searchDirection, workspace.preconditionedDirection);
    }

    double trueResidualNormSquared =
        detail::computeExactResidualNormSquared(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
    if (!std::isfinite(trueResidualNormSquared) || trueResidualNormSquared > toleranceNormSquared) {
        if (!std::isfinite(trueResidualNormSquared)) {
            std::fill(solution.begin(), solution.end(), 0.0);
            trueResidualNormSquared = rightHandSideNormSquared;
        }
        const std::uint32_t fallbackSweeps = std::min<std::uint32_t>(maximumIterations, 128U);
        for (std::uint32_t sweep = 0U; sweep < fallbackSweeps && trueResidualNormSquared > toleranceNormSquared;
             ++sweep) {
            detail::applyDampedJacobiSweep(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
            trueResidualNormSquared =
                detail::computeExactResidualNormSquared(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
        }
    }

    result.finalResidualNorm = std::sqrt(std::max(trueResidualNormSquared, 0.0));
    result.relativeResidual = result.finalResidualNorm / rightHandSideNorm;
    result.converged = std::isfinite(result.relativeResidual) && (result.relativeResidual <= clampedTolerance);
    return result;
}

SparseVoronoiSolveResult solveSparseVoronoiLinearSystem(const SparseVoronoiLinearSystem& linearSystem,
                                                        std::vector<double>& solution, bool warmStartFromSolution,
                                                        core::WorkQueue* workQueue, double relativeTolerance,
                                                        std::uint32_t maximumIterations,
                                                        SparseVoronoiMultigridHierarchy* multigridHierarchy) {
    thread_local SparseVoronoiSolverWorkspace threadLocalWorkspace{};
    return solveSparseVoronoiLinearSystem(linearSystem, solution, threadLocalWorkspace, warmStartFromSolution,
                                          workQueue, relativeTolerance, maximumIterations, multigridHierarchy);
}

} // namespace derivean::simulation::columnClimate
