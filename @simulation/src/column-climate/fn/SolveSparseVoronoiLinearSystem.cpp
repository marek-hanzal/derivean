// Cohesive right-preconditioned BiCGSTAB sparse Voronoi PDE solver (336 lines): Highway 1.4.0 SIMD vector updates,
// deterministic chunked CompensatedSum dots, multigrid preconditioning, and Jacobi breakdown recovery.
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"

#include "column-climate/fn/ApplySparseVoronoiMultigridCycle.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <hwy/highway.h>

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
    const std::size_t cellCount = linearSystem.cellCount;
    if (cellCount == 0U || linearSystem.rightHandSide.size() != cellCount) {
        solution.clear();
        result.converged = true;
        return result;
    }

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    core::WorkQueue* activeWorkQueue =
        (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells) ? workQueue : nullptr;
    scratchMemory::ScopedPooledWorkspace<SparseVoronoiSolverWorkspace> pooledWorkspace(workspace, cellCount);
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

    bool useMultigrid = isSparseVoronoiMultigridCompatible(multigridHierarchy, cellCount);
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
        if (!useMultigrid) {
            return;
        }
        bool allFinite = true;
        applySparseVoronoiMultigridCycle(linearSystem, *multigridHierarchy, workspace.inverseDiagonal, inputVector,
                                         outputVector, chunkSize, activeWorkQueue, &allFinite);
        if (!allFinite) {
            for (std::size_t fillIndex = 0U; fillIndex < cellCount; ++fillIndex) {
                outputVector[fillIndex] = inverseDiagonal[fillIndex] * inputVector[fillIndex];
            }
            useMultigrid = false;
        }
    };

    double previousShadowDot = detail::initializeBiConjugateRestart(workspace, cellCount, chunkSize, activeWorkQueue);
    applyMultigridIfActive(workspace.searchDirection, workspace.preconditionedDirection);

    auto restartWithJacobi = [&]() {
        useMultigrid = false;
        detail::applyDampedJacobiSweep(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
        detail::applyDampedJacobiSweep(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
        residualNormSquared =
            detail::computeExactResidualNormSquared(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
        if (!std::isfinite(residualNormSquared)) {
            std::fill(solution.begin(), solution.end(), 0.0);
            std::copy(linearSystem.rightHandSide.begin(), linearSystem.rightHandSide.end(), workspace.residual.begin());
            residualNormSquared = rightHandSideNormSquared;
        }
        previousShadowDot = detail::initializeBiConjugateRestart(workspace, cellCount, chunkSize, activeWorkQueue);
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
                namespace highway = hwy::HWY_NAMESPACE;
                const highway::ScalableTag<double> doubleTag;
                const std::size_t laneCount = highway::Lanes(doubleTag);
                const auto negativeAlphaVector = highway::Set(doubleTag, -stepAlpha);
                world::CompensatedSum localIntermediateNorm{};
                planetColumns::HighwayCompensatedAccumulator intermediateNormAccumulator(doubleTag);
                std::size_t cellIndex = beginIndex;
                if (laneCount <= 16U) {
                    for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                        const auto nextValue = highway::MulAdd(
                            negativeAlphaVector, highway::LoadU(doubleTag, matrixTimesDirection + cellIndex),
                            highway::LoadU(doubleTag, residualData + cellIndex));
                        highway::StoreU(nextValue, doubleTag, intermediateResidual + cellIndex);
                        if (!useMultigrid) {
                            highway::StoreU(
                                highway::Mul(highway::LoadU(doubleTag, inverseDiagonal + cellIndex), nextValue),
                                doubleTag, preconditionedIntermediate + cellIndex);
                        }
                        intermediateNormAccumulator.accumulate(highway::Mul(nextValue, nextValue));
                    }
                    intermediateNormAccumulator.flushInto(localIntermediateNorm);
                }
                for (; cellIndex < endIndex; ++cellIndex) {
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
                    namespace highway = hwy::HWY_NAMESPACE;
                    const highway::ScalableTag<double> doubleTag;
                    const std::size_t laneCount = highway::Lanes(doubleTag);
                    const auto alphaVector = highway::Set(doubleTag, stepAlpha);
                    std::size_t cellIndex = beginIndex;
                    for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                        highway::StoreU(highway::MulAdd(alphaVector,
                                                        highway::LoadU(doubleTag, preconditionedDirection + cellIndex),
                                                        highway::LoadU(doubleTag, solutionData + cellIndex)),
                                        doubleTag, solutionData + cellIndex);
                    }
                    for (; cellIndex < endIndex; ++cellIndex) {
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
                namespace highway = hwy::HWY_NAMESPACE;
                const highway::ScalableTag<double> doubleTag;
                const std::size_t laneCount = highway::Lanes(doubleTag);
                const auto alphaVector = highway::Set(doubleTag, stepAlpha);
                const auto omegaVector = highway::Set(doubleTag, stabilizationOmega);
                const auto negativeOmegaVector = highway::Set(doubleTag, -stabilizationOmega);
                world::CompensatedSum localResidualNorm{};
                world::CompensatedSum localNextShadowDot{};
                planetColumns::HighwayCompensatedAccumulator residualNormAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator shadowDotAccumulator(doubleTag);
                std::size_t cellIndex = beginIndex;
                if (laneCount <= 16U) {
                    for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                        const auto solutionStep = highway::MulAdd(
                            alphaVector, highway::LoadU(doubleTag, preconditionedDirection + cellIndex),
                            highway::Mul(omegaVector,
                                         highway::LoadU(doubleTag, preconditionedIntermediate + cellIndex)));
                        highway::StoreU(highway::Add(highway::LoadU(doubleTag, solutionData + cellIndex), solutionStep),
                                        doubleTag, solutionData + cellIndex);
                        const auto updatedResidual = highway::MulAdd(
                            negativeOmegaVector, highway::LoadU(doubleTag, matrixTimesIntermediate + cellIndex),
                            highway::LoadU(doubleTag, intermediateResidual + cellIndex));
                        highway::StoreU(updatedResidual, doubleTag, residualData + cellIndex);
                        residualNormAccumulator.accumulate(highway::Mul(updatedResidual, updatedResidual));
                        shadowDotAccumulator.accumulate(
                            highway::Mul(highway::LoadU(doubleTag, shadowData + cellIndex), updatedResidual));
                    }
                    residualNormAccumulator.flushInto(localResidualNorm);
                    shadowDotAccumulator.flushInto(localNextShadowDot);
                }
                for (; cellIndex < endIndex; ++cellIndex) {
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
                namespace highway = hwy::HWY_NAMESPACE;
                const highway::ScalableTag<double> doubleTag;
                const std::size_t laneCount = highway::Lanes(doubleTag);
                const auto betaVector = highway::Set(doubleTag, conjugateBeta);
                const auto negativeOmegaVector = highway::Set(doubleTag, -stabilizationOmega);
                std::size_t cellIndex = beginIndex;
                for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                    const auto shiftedSearch = highway::MulAdd(
                        negativeOmegaVector, highway::LoadU(doubleTag, matrixTimesDirection + cellIndex),
                        highway::LoadU(doubleTag, searchData + cellIndex));
                    const auto updatedSearch =
                        highway::MulAdd(betaVector, shiftedSearch, highway::LoadU(doubleTag, residualData + cellIndex));
                    highway::StoreU(updatedSearch, doubleTag, searchData + cellIndex);
                    if (!useMultigrid) {
                        highway::StoreU(
                            highway::Mul(highway::LoadU(doubleTag, inverseDiagonal + cellIndex), updatedSearch),
                            doubleTag, preconditionedDirection + cellIndex);
                    }
                }
                for (; cellIndex < endIndex; ++cellIndex) {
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

    const double trueResidualNormSquared =
        detail::runPostSolveJacobiRecovery(linearSystem, solution, workspace, rightHandSideNormSquared,
                                           toleranceNormSquared, maximumIterations, chunkSize, activeWorkQueue);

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
    thread_local scratchMemory::ManagedThreadLocalScratch<SparseVoronoiSolverWorkspace> threadLocalWorkspaceScratch{};
    return solveSparseVoronoiLinearSystem(linearSystem, solution, threadLocalWorkspaceScratch.get(),
                                          warmStartFromSolution, workQueue, relativeTolerance, maximumIterations,
                                          multigridHierarchy);
}

} // namespace derivean::simulation::columnClimate
