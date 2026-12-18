// Cohesive visco-plastic thin-shell plate Picard-PCG solver (~610 lines): pairs exact updated operator A(v) with a
// mutually consistent SPD tangent-block multigrid hierarchy, guards every r^T z and p^T A p inner product with
// rollback-and-rebuild retry, enforces tight nonlinear residual (<= 0.02) and active-triangle strain-rate Picard
// convergence, distinguishes termination causes, and uses Google Highway SIMD (docs/credits.md).
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"

#include "crustal-surface/fn/ThinShellLinearAlgebra.hpp"
#include "crustal-surface/fn/UpdatePlateDamage.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t parallelDegreeChunkSize = 4096U;
constexpr double plasticYieldActivityThreshold = 1.0e-4;

enum class LinearSolveAttemptOutcome : std::uint8_t {
    converged = 0U,
    iterationLimitReached = 1U,
    nonPositivePreconditioner = 2U,
    nonPositiveOperator = 3U,
    residualWorsened = 4U,
};

struct LinearSolveAttemptResult {
    LinearSolveAttemptOutcome outcome = LinearSolveAttemptOutcome::converged;
    std::uint32_t iterationsCompleted = 0U;
    double initialEnergyNorm = 0.0;
    double finalEnergyNorm = 0.0;
    double finalLinearResidualNormSquared = 0.0;
};

[[nodiscard]] bool hasAnyYieldingTriangle(std::span<const double> trianglePlasticYieldFractions) noexcept {
    for (double yieldFraction : trianglePlasticYieldFractions) {
        if (yieldFraction > plasticYieldActivityThreshold) {
            return true;
        }
    }
    return false;
}

// Deterministically computes relative L2 change of triangle strain-rate invariants across actively yielding plate
// boundary triangles (falling back to all triangles when no triangle yields) with exact 1T == NT bitwise parity.
[[nodiscard]] double computeActiveTriangleStrainRateRelativeChange(
    std::span<const double> previousTriangleStrainRates, std::span<const double> currentTriangleStrainRates,
    std::span<const double> trianglePlasticYieldFractions, core::WorkQueue* workQueue) {
    const std::size_t triangleCount = std::min(
        {previousTriangleStrainRates.size(), currentTriangleStrainRates.size(), trianglePlasticYieldFractions.size()});
    if (triangleCount == 0U) {
        return 0.0;
    }
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (triangleCount + parallelDegreeChunkSize - 1U) / parallelDegreeChunkSize);
    std::vector<double> chunkYieldingDeltaSquared(chunkCount, 0.0);
    std::vector<double> chunkYieldingReferenceSquared(chunkCount, 0.0);
    std::vector<double> chunkAllDeltaSquared(chunkCount, 0.0);
    std::vector<double> chunkAllReferenceSquared(chunkCount, 0.0);

    const auto evaluateChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t begin = chunkIndex * parallelDegreeChunkSize;
        const std::size_t end = std::min(begin + parallelDegreeChunkSize, triangleCount);
        world::CompensatedSum yieldingDeltaSum{};
        world::CompensatedSum yieldingReferenceSum{};
        world::CompensatedSum allDeltaSum{};
        world::CompensatedSum allReferenceSum{};
        for (std::size_t triangleIndex = begin; triangleIndex < end; ++triangleIndex) {
            const double previousRate = previousTriangleStrainRates[triangleIndex];
            const double currentRate = currentTriangleStrainRates[triangleIndex];
            const double delta = currentRate - previousRate;
            const double deltaSquared = delta * delta;
            const double peakRate = std::max(std::abs(currentRate), std::abs(previousRate));
            const double referenceSquared = peakRate * peakRate;
            world::accumulate(allDeltaSum, deltaSquared);
            world::accumulate(allReferenceSum, referenceSquared);
            if (trianglePlasticYieldFractions[triangleIndex] > plasticYieldActivityThreshold) {
                world::accumulate(yieldingDeltaSum, deltaSquared);
                world::accumulate(yieldingReferenceSum, referenceSquared);
            }
        }
        chunkYieldingDeltaSquared[chunkIndex] = world::combined(yieldingDeltaSum);
        chunkYieldingReferenceSquared[chunkIndex] = world::combined(yieldingReferenceSum);
        chunkAllDeltaSquared[chunkIndex] = world::combined(allDeltaSum);
        chunkAllReferenceSquared[chunkIndex] = world::combined(allReferenceSum);
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, evaluateChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            evaluateChunk(chunkIndex);
        }
    }

    world::CompensatedSum totalYieldingDelta{};
    world::CompensatedSum totalYieldingReference{};
    world::CompensatedSum totalAllDelta{};
    world::CompensatedSum totalAllReference{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalYieldingDelta, chunkYieldingDeltaSquared[chunkIndex]);
        world::accumulate(totalYieldingReference, chunkYieldingReferenceSquared[chunkIndex]);
        world::accumulate(totalAllDelta, chunkAllDeltaSquared[chunkIndex]);
        world::accumulate(totalAllReference, chunkAllReferenceSquared[chunkIndex]);
    }
    const double yieldingReference = world::combined(totalYieldingReference);
    if (yieldingReference > 0.0) {
        return std::sqrt(std::max(0.0, world::combined(totalYieldingDelta)) / yieldingReference);
    }
    const double allReference = world::combined(totalAllReference);
    if (allReference > 0.0) {
        return std::sqrt(std::max(0.0, world::combined(totalAllDelta)) / allReference);
    }
    return 0.0;
}

template <typename Callback>
void dispatchDegreeRanges(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && count >= 2U * parallelDegreeChunkSize) {
        const std::size_t chunkCount = (count + parallelDegreeChunkSize - 1U) / parallelDegreeChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * parallelDegreeChunkSize;
            const std::size_t end = std::min(begin + parallelDegreeChunkSize, count);
            callback(begin, end);
        });
    } else {
        callback(0U, count);
    }
}

[[nodiscard]] std::expected<double, std::string> rebuildPreconditionerAndReferenceNorm(
    const sphericalMultigrid::TangentBlockMatrixView& matrixView, std::uint32_t subdivisionLevel,
    std::uint32_t coarseCycleCount, std::span<const double> rightHandSide,
    std::optional<sphericalMultigrid::TangentBlockMultigridHierarchy>& cachedMultigrid,
    std::vector<double>& preconditionedResidual, std::vector<double>& innerProductScratch,
    sphericalMultigrid::TangentBlockMultigridWorkspace& multigridWorkspace, std::uint32_t& preconditionerRebuildCount,
    core::WorkQueue* workQueue) {
    const bool hadCachedHierarchy = cachedMultigrid.has_value();
    auto multigridResult = sphericalMultigrid::buildTangentBlockMultigridHierarchy(matrixView, subdivisionLevel,
                                                                                   coarseCycleCount, workQueue);
    if (!multigridResult) {
        return std::unexpected(std::move(multigridResult.error()));
    }
    cachedMultigrid = std::move(*multigridResult);
    if (hadCachedHierarchy) {
        ++preconditionerRebuildCount;
    }
    sphericalMultigrid::applyTangentBlockMultigridPreconditioner(matrixView, *cachedMultigrid, rightHandSide,
                                                                 preconditionedResidual, multigridWorkspace, workQueue);
    const double referenceEnergyNorm =
        computeDeterministicInnerProduct(rightHandSide, preconditionedResidual, innerProductScratch, workQueue);
    if (!(referenceEnergyNorm > 0.0) || !std::isfinite(referenceEnergyNorm)) {
        return std::unexpected("Crustal plate motion solver preconditioner produced non-positive reference energy");
    }
    return referenceEnergyNorm;
}

[[nodiscard]] LinearSolveAttemptResult runLinearConjugateGradientAttempt(
    const sphericalMultigrid::TangentBlockMatrixView& matrixView,
    const sphericalMultigrid::TangentBlockMultigridHierarchy& multigridHierarchy,
    bool preconditionerMatchesCurrentOperator, double initialResidualNormSquared, double referenceEnergyNorm,
    double rightHandSideNormSquared, std::uint32_t maximumLinearIterations, double linearToleranceSquared,
    std::vector<double>& velocity, std::vector<double>& residual, std::vector<double>& preconditionedResidual,
    std::vector<double>& searchDirection, std::vector<double>& operatorProduct,
    std::vector<double>& innerProductScratch, sphericalMultigrid::TangentBlockMultigridWorkspace& multigridWorkspace,
    core::WorkQueue* workQueue) {
    if (!(referenceEnergyNorm > 0.0) || !std::isfinite(referenceEnergyNorm)) {
        return LinearSolveAttemptResult{
            .outcome = LinearSolveAttemptOutcome::nonPositivePreconditioner,
            .iterationsCompleted = 0U,
            .initialEnergyNorm = 0.0,
            .finalEnergyNorm = 0.0,
            .finalLinearResidualNormSquared = initialResidualNormSquared,
        };
    }

    sphericalMultigrid::applyTangentBlockMultigridPreconditioner(matrixView, multigridHierarchy, residual,
                                                                 preconditionedResidual, multigridWorkspace, workQueue);
    const double initialEnergyNorm =
        computeDeterministicInnerProduct(residual, preconditionedResidual, innerProductScratch, workQueue);
    if (!(initialEnergyNorm > 0.0) || !std::isfinite(initialEnergyNorm)) {
        return LinearSolveAttemptResult{
            .outcome = LinearSolveAttemptOutcome::nonPositivePreconditioner,
            .iterationsCompleted = 0U,
            .initialEnergyNorm = initialEnergyNorm,
            .finalEnergyNorm = initialEnergyNorm,
            .finalLinearResidualNormSquared = initialResidualNormSquared,
        };
    }

    searchDirection = preconditionedResidual;
    double currentEnergyNorm = initialEnergyNorm;
    const double baselineEnergyNorm = std::max({referenceEnergyNorm, currentEnergyNorm, 1.0e-300});
    const double targetEnergyNorm = linearToleranceSquared * baselineEnergyNorm;
    const std::size_t degreeCount = velocity.size();
    std::uint32_t iterationsCompleted = 0U;
    bool converged = false;

    for (std::uint32_t linearIteration = 0U; linearIteration < maximumLinearIterations; ++linearIteration) {
        const double denominator = multiplyTangentBlockOperatorAndInnerProduct(
            matrixView, searchDirection, operatorProduct, innerProductScratch, workQueue);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) {
            return LinearSolveAttemptResult{
                .outcome = LinearSolveAttemptOutcome::nonPositiveOperator,
                .iterationsCompleted = iterationsCompleted,
                .initialEnergyNorm = initialEnergyNorm,
                .finalEnergyNorm = currentEnergyNorm,
                .finalLinearResidualNormSquared =
                    computeDeterministicInnerProduct(residual, residual, innerProductScratch, workQueue),
            };
        }
        const double stepLength = currentEnergyNorm / denominator;
        if (!std::isfinite(stepLength)) {
            return LinearSolveAttemptResult{
                .outcome = LinearSolveAttemptOutcome::nonPositiveOperator,
                .iterationsCompleted = iterationsCompleted,
                .initialEnergyNorm = initialEnergyNorm,
                .finalEnergyNorm = currentEnergyNorm,
                .finalLinearResidualNormSquared =
                    computeDeterministicInnerProduct(residual, residual, innerProductScratch, workQueue),
            };
        }
        dispatchDegreeRanges(degreeCount, workQueue, [&](std::size_t begin, std::size_t end) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto stepVector = highway::Set(doubleTag, stepLength);
            double* velocityData = velocity.data();
            double* residualData = residual.data();
            const double* directionData = searchDirection.data();
            const double* productData = operatorProduct.data();
            std::size_t index = begin;
            for (; index + laneCount <= end; index += laneCount) {
                const auto nextVelocity = highway::MulAdd(stepVector, highway::LoadU(doubleTag, directionData + index),
                                                          highway::LoadU(doubleTag, velocityData + index));
                const auto nextResidual = highway::NegMulAdd(stepVector, highway::LoadU(doubleTag, productData + index),
                                                             highway::LoadU(doubleTag, residualData + index));
                highway::StoreU(nextVelocity, doubleTag, velocityData + index);
                highway::StoreU(nextResidual, doubleTag, residualData + index);
            }
            for (; index < end; ++index) {
                velocityData[index] += stepLength * directionData[index];
                residualData[index] -= stepLength * productData[index];
            }
        });
        ++iterationsCompleted;

        sphericalMultigrid::applyTangentBlockMultigridPreconditioner(
            matrixView, multigridHierarchy, residual, preconditionedResidual, multigridWorkspace, workQueue);
        const double nextEnergyNorm =
            computeDeterministicInnerProduct(residual, preconditionedResidual, innerProductScratch, workQueue);
        if (!(nextEnergyNorm > 0.0) || !std::isfinite(nextEnergyNorm)) {
            const double residualNormSquared =
                computeDeterministicInnerProduct(residual, residual, innerProductScratch, workQueue);
            if (residualNormSquared == 0.0) {
                return LinearSolveAttemptResult{
                    .outcome = LinearSolveAttemptOutcome::converged,
                    .iterationsCompleted = iterationsCompleted,
                    .initialEnergyNorm = initialEnergyNorm,
                    .finalEnergyNorm = 0.0,
                    .finalLinearResidualNormSquared = 0.0,
                };
            }
            return LinearSolveAttemptResult{
                .outcome = LinearSolveAttemptOutcome::nonPositivePreconditioner,
                .iterationsCompleted = iterationsCompleted,
                .initialEnergyNorm = initialEnergyNorm,
                .finalEnergyNorm = nextEnergyNorm,
                .finalLinearResidualNormSquared = residualNormSquared,
            };
        }
        if (nextEnergyNorm <= targetEnergyNorm) {
            currentEnergyNorm = nextEnergyNorm;
            if (!preconditionerMatchesCurrentOperator) {
                const double currentResidualNormSquared =
                    computeDeterministicInnerProduct(residual, residual, innerProductScratch, workQueue);
                // If a reused preconditioner is much stiffer than the newly yielded operator A(v), r^T M^{-1} r can
                // cross targetEnergyNorm while ||r||_2 / ||b||_2 is still large; trigger a complete hierarchy rebuild.
                if (!std::isfinite(currentResidualNormSquared) ||
                    currentResidualNormSquared > 100.0 * linearToleranceSquared * rightHandSideNormSquared) {
                    return LinearSolveAttemptResult{
                        .outcome = LinearSolveAttemptOutcome::residualWorsened,
                        .iterationsCompleted = iterationsCompleted,
                        .initialEnergyNorm = initialEnergyNorm,
                        .finalEnergyNorm = currentEnergyNorm,
                        .finalLinearResidualNormSquared = currentResidualNormSquared,
                    };
                }
            }
            converged = true;
            break;
        }
        const double directionScale = nextEnergyNorm / currentEnergyNorm;
        sphericalMultigrid::updateConjugateGradientSearchDirection(preconditionedResidual, directionScale,
                                                                   searchDirection, workQueue);
        currentEnergyNorm = nextEnergyNorm;
    }

    const double finalLinearResidualNormSquared =
        computeDeterministicInnerProduct(residual, residual, innerProductScratch, workQueue);
    const bool residualBecameWorse =
        !std::isfinite(finalLinearResidualNormSquared) ||
        (finalLinearResidualNormSquared > initialResidualNormSquared &&
         finalLinearResidualNormSquared > linearToleranceSquared * rightHandSideNormSquared &&
         (!converged || (finalLinearResidualNormSquared > 4.0 * initialResidualNormSquared &&
                         finalLinearResidualNormSquared > 100.0 * linearToleranceSquared * rightHandSideNormSquared)));
    if (residualBecameWorse) {
        return LinearSolveAttemptResult{
            .outcome = LinearSolveAttemptOutcome::residualWorsened,
            .iterationsCompleted = iterationsCompleted,
            .initialEnergyNorm = initialEnergyNorm,
            .finalEnergyNorm = currentEnergyNorm,
            .finalLinearResidualNormSquared = finalLinearResidualNormSquared,
        };
    }
    return LinearSolveAttemptResult{
        .outcome = converged ? LinearSolveAttemptOutcome::converged : LinearSolveAttemptOutcome::iterationLimitReached,
        .iterationsCompleted = iterationsCompleted,
        .initialEnergyNorm = initialEnergyNorm,
        .finalEnergyNorm = currentEnergyNorm,
        .finalLinearResidualNormSquared = finalLinearResidualNormSquared,
    };
}

} // namespace

std::expected<PlateMotionSolveSummary, std::string> solveViscoPlasticPlateMotion(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ThinShellCellInputs& inputs,
    double durationSeconds, const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t degreeCount = static_cast<std::size_t>(cellCount) * 2U;
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);

    std::vector<double> velocity(degreeCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        velocity[2U * cellIndex] = static_cast<double>(stateInOut.plateVelocityEastMetersPerSecond[cellIndex]);
        velocity[2U * cellIndex + 1U] = static_cast<double>(stateInOut.plateVelocityNorthMetersPerSecond[cellIndex]);
    }

    ThinShellAssembledSystem system{};
    std::vector<double> previousVelocity(degreeCount, 0.0);
    std::vector<double> previousTriangleStrainRates;
    std::vector<double> residual(degreeCount, 0.0);
    std::vector<double> preconditionedResidual(degreeCount, 0.0);
    std::vector<double> searchDirection(degreeCount, 0.0);
    std::vector<double> operatorProduct(degreeCount, 0.0);
    std::vector<double> innerProductScratch;
    sphericalMultigrid::TangentBlockMultigridWorkspace multigridWorkspace{};
    std::optional<sphericalMultigrid::TangentBlockMultigridHierarchy> cachedMultigrid;

    PlateMotionSolveSummary summary{};
    const std::uint32_t maximumPicard = std::max<std::uint32_t>(configuration.maximumPicardIterations, 1U);
    const std::uint32_t maximumLinearIterations =
        std::max<std::uint32_t>(configuration.maximumLinearSolverIterations, 1U);
    const double linearToleranceSquared =
        configuration.linearSolverRelativeTolerance * configuration.linearSolverRelativeTolerance;
    // V-cycle with 1.8x P0 coarse-grid over-relaxation cancels per-level aggregation stiffening in O(N) work.
    const std::uint32_t coarseCycleCount = 1U;
    const std::uint32_t rebuildIterationThreshold = configuration.preconditionerRebuildIterationThreshold;
    std::uint32_t lastLinearIterations = 0U;
    double referenceEnergyNorm = 0.0;
    double rightHandSideNormSquared = 0.0;
    bool rheologyEvaluatedForCurrentVelocity = false;
    bool systemAssembledForCurrentVelocity = false;
    bool exitedPurelyLinearPicardZero = false;
    bool finalNonlinearResidualComputed = false;
    bool cachedMultigridMatchesCurrentOperator = false;
    bool forcePreconditionerRebuild = false;

    for (std::uint32_t picardIteration = 0U; picardIteration < maximumPicard; ++picardIteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Crustal plate motion solver cancelled");
        }
        if (!rheologyEvaluatedForCurrentVelocity) {
            evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, inputs, stateInOut.plasticDamage,
                                              velocity, configuration, system, workQueue, picardIteration > 0U);
        }
        const bool preSolveAnyYielding =
            picardIteration == 0U && hasAnyYieldingTriangle(system.trianglePlasticYieldFractions);
        if (!systemAssembledForCurrentVelocity) {
            assembleThinShellPlateSystem(surfaceGrid, planetRadiusMeters, inputs, configuration, picardIteration == 0U,
                                         system, workQueue);
        }
        systemAssembledForCurrentVelocity = false;

        if (picardIteration == 0U) {
            rightHandSideNormSquared = computeDeterministicInnerProduct(
                system.rightHandSideNewtons, system.rightHandSideNewtons, innerProductScratch, workQueue);
            if (!std::isfinite(rightHandSideNormSquared)) {
                return std::unexpected("Crustal plate motion solver produced non-finite right-hand side norm");
            }
        }
        if (!(rightHandSideNormSquared > 0.0)) {
            std::fill(velocity.begin(), velocity.end(), 0.0);
            summary.picardIterationsCompleted = 1U;
            summary.finalRelativeNonlinearResidual = 0.0;
            summary.terminationStatus = PlateMotionTerminationStatus::exactZeroResidual;
            summary.solverConverged = true;
            rheologyEvaluatedForCurrentVelocity = false;
            finalNonlinearResidualComputed = true;
            break;
        }

        const auto matrixView = system.matrixView();
        // Keep the complete cached multigrid hierarchy untouched between rebuilds (never partially overwrite fine
        // matrix entries against stale diagonal inverses and coarse levels) while always applying the exact updated
        // visco-plastic operator A(v). Rebuild consistently on first yield onset or when linear iterations exceed
        // threshold.
        if (!cachedMultigrid || forcePreconditionerRebuild || lastLinearIterations >= rebuildIterationThreshold) {
            auto referenceResult = rebuildPreconditionerAndReferenceNorm(
                matrixView, surfaceGrid.subdivisionLevel, coarseCycleCount, system.rightHandSideNewtons,
                cachedMultigrid, preconditionedResidual, innerProductScratch, multigridWorkspace,
                summary.preconditionerRebuildCount, workQueue);
            if (!referenceResult) {
                return std::unexpected(std::move(referenceResult.error()));
            }
            referenceEnergyNorm = *referenceResult;
            cachedMultigridMatchesCurrentOperator = true;
            forcePreconditionerRebuild = false;
        } else {
            cachedMultigridMatchesCurrentOperator = false;
        }

        previousVelocity = velocity;
        lastLinearIterations = 0U;
        const double initialResidualNormSquared = computeTangentBlockResidualAndNormSquared(
            matrixView, velocity, system.rightHandSideNewtons, residual, innerProductScratch, workQueue);
        if (!std::isfinite(initialResidualNormSquared)) {
            return std::unexpected("Crustal plate motion solver produced non-finite linear residual");
        }

        bool linearSolveWellBehaved = true;
        bool exactZeroLinearResidual = (initialResidualNormSquared == 0.0);
        if (initialResidualNormSquared > linearToleranceSquared * rightHandSideNormSquared) {
            LinearSolveAttemptResult attempt = runLinearConjugateGradientAttempt(
                matrixView, *cachedMultigrid, cachedMultigridMatchesCurrentOperator, initialResidualNormSquared,
                referenceEnergyNorm, rightHandSideNormSquared, maximumLinearIterations, linearToleranceSquared,
                velocity, residual, preconditionedResidual, searchDirection, operatorProduct, innerProductScratch,
                multigridWorkspace, workQueue);
            lastLinearIterations = attempt.iterationsCompleted;
            summary.totalLinearSolverIterations += attempt.iterationsCompleted;
            if (attempt.outcome == LinearSolveAttemptOutcome::nonPositivePreconditioner) {
                ++summary.nonPositivePreconditionerEventCount;
            }

            const bool requiresRebuildRetry = attempt.outcome == LinearSolveAttemptOutcome::nonPositivePreconditioner ||
                                              attempt.outcome == LinearSolveAttemptOutcome::nonPositiveOperator ||
                                              attempt.outcome == LinearSolveAttemptOutcome::residualWorsened;
            if (requiresRebuildRetry && !cachedMultigridMatchesCurrentOperator) {
                // Rollback trial velocity to pre-PCG state, rebuild the complete consistent hierarchy for current A(v),
                // recompute the reference energy norm, and retry PCG once.
                velocity = previousVelocity;
                auto retryReference = rebuildPreconditionerAndReferenceNorm(
                    matrixView, surfaceGrid.subdivisionLevel, coarseCycleCount, system.rightHandSideNewtons,
                    cachedMultigrid, preconditionedResidual, innerProductScratch, multigridWorkspace,
                    summary.preconditionerRebuildCount, workQueue);
                if (!retryReference) {
                    return std::unexpected(std::move(retryReference.error()));
                }
                referenceEnergyNorm = *retryReference;
                cachedMultigridMatchesCurrentOperator = true;
                const double retryInitialResidualNormSquared = computeTangentBlockResidualAndNormSquared(
                    matrixView, velocity, system.rightHandSideNewtons, residual, innerProductScratch, workQueue);
                attempt = runLinearConjugateGradientAttempt(
                    matrixView, *cachedMultigrid, true, retryInitialResidualNormSquared, referenceEnergyNorm,
                    rightHandSideNormSquared, maximumLinearIterations, linearToleranceSquared, velocity, residual,
                    preconditionedResidual, searchDirection, operatorProduct, innerProductScratch, multigridWorkspace,
                    workQueue);
                lastLinearIterations = attempt.iterationsCompleted;
                summary.totalLinearSolverIterations += attempt.iterationsCompleted;
                if (attempt.outcome == LinearSolveAttemptOutcome::nonPositivePreconditioner) {
                    ++summary.nonPositivePreconditionerEventCount;
                }
            }

            if (attempt.outcome == LinearSolveAttemptOutcome::nonPositivePreconditioner ||
                attempt.outcome == LinearSolveAttemptOutcome::nonPositiveOperator) {
                return std::unexpected(
                    "Crustal plate motion solver encountered non-positive or non-finite PCG product");
            }
            if (!std::isfinite(attempt.finalLinearResidualNormSquared)) {
                return std::unexpected("Crustal plate motion solver produced non-finite linear residual after PCG");
            }
            if (attempt.outcome == LinearSolveAttemptOutcome::residualWorsened) {
                // With a fresh SPD hierarchy and finite PCG products, A-energy error decreased even if unweighted
                // Euclidean residual wiggled; prohibit early Picard exit on this iteration rather than aborting.
                linearSolveWellBehaved = false;
            } else {
                const bool metLinearTolerance =
                    attempt.outcome == LinearSolveAttemptOutcome::converged ||
                    attempt.finalLinearResidualNormSquared <= linearToleranceSquared * rightHandSideNormSquared;
                linearSolveWellBehaved = metLinearTolerance && attempt.iterationsCompleted > 0U;
                exactZeroLinearResidual = (attempt.finalLinearResidualNormSquared == 0.0);
            }
        }

        rheologyEvaluatedForCurrentVelocity = false;
        if (picardIteration > 0U) {
            double deltaSquared = 0.0;
            double velocitySquared = 0.0;
            relaxPlateVelocityAndComputeNorms(previousVelocity, velocity, innerProductScratch, deltaSquared,
                                              velocitySquared, workQueue);
            summary.picardIterationsCompleted = picardIteration + 1U;
            const bool velocityChangeWithinTolerance =
                velocitySquared > 0.0 && std::isfinite(deltaSquared) && std::isfinite(velocitySquared) &&
                std::sqrt(deltaSquared / velocitySquared) <= configuration.picardRelativeVelocityTolerance;
            if (linearSolveWellBehaved && (exactZeroLinearResidual || velocityChangeWithinTolerance)) {
                previousTriangleStrainRates = system.triangleStrainRateInvariantsPerSecond;
                evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, inputs, stateInOut.plasticDamage,
                                                  velocity, configuration, system, workQueue, true);
                assembleThinShellPlateSystem(surfaceGrid, planetRadiusMeters, inputs, configuration, false, system,
                                             workQueue);
                rheologyEvaluatedForCurrentVelocity = true;
                systemAssembledForCurrentVelocity = true;
                const double candidateResidualNormSquared = computeTangentBlockResidualAndNormSquared(
                    system.matrixView(), velocity, system.rightHandSideNewtons, residual, innerProductScratch,
                    workQueue);
                const double candidateRelativeResidual =
                    std::sqrt(candidateResidualNormSquared / rightHandSideNormSquared);
                if (!std::isfinite(candidateRelativeResidual)) {
                    return std::unexpected("Crustal plate motion solver produced non-finite nonlinear residual");
                }
                const double activeStrainRateRelativeChange = computeActiveTriangleStrainRateRelativeChange(
                    previousTriangleStrainRates, system.triangleStrainRateInvariantsPerSecond,
                    system.trianglePlasticYieldFractions, workQueue);
                summary.finalActiveTriangleStrainRateRelativeChange = activeStrainRateRelativeChange;
                const double maximumConvergedNonlinearResidual =
                    std::clamp(configuration.picardRelativeVelocityTolerance, 1.0e-4, 2.0e-2);
                const double maximumConvergedActiveStrainRateChange =
                    std::clamp(2.0 * configuration.picardRelativeVelocityTolerance, 2.0e-4, 4.0e-2);
                if (candidateRelativeResidual == 0.0 ||
                    (candidateRelativeResidual <= maximumConvergedNonlinearResidual &&
                     activeStrainRateRelativeChange <= maximumConvergedActiveStrainRateChange)) {
                    summary.finalRelativeNonlinearResidual = candidateRelativeResidual;
                    summary.terminationStatus = (candidateRelativeResidual == 0.0)
                                                    ? PlateMotionTerminationStatus::exactZeroResidual
                                                    : PlateMotionTerminationStatus::toleranceConverged;
                    summary.solverConverged = true;
                    finalNonlinearResidualComputed = true;
                    break;
                }
            }
        } else {
            summary.picardIterationsCompleted = 1U;
            // Re-evaluate rheology at the newly solved velocity before testing whether the shell is purely linear;
            // checking stale pre-solve yield fractions would prematurely exit Picard 0 from a zero initial guess.
            evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, inputs, stateInOut.plasticDamage,
                                              velocity, configuration, system, workQueue, true);
            rheologyEvaluatedForCurrentVelocity = true;
            const bool postSolveAnyYielding = hasAnyYieldingTriangle(system.trianglePlasticYieldFractions);
            if (linearSolveWellBehaved && !preSolveAnyYielding && !postSolveAnyYielding) {
                exitedPurelyLinearPicardZero = true;
                summary.terminationStatus = exactZeroLinearResidual ? PlateMotionTerminationStatus::exactZeroResidual
                                                                    : PlateMotionTerminationStatus::toleranceConverged;
                summary.solverConverged = true;
                break;
            }
            // If Picard 0 transitioned from an unyielded elastic shell to newly yielded plate boundaries, rebuild
            // the multigrid hierarchy on Picard 1 rather than preconditioning a 10^4x contrast jump with uniform M_0.
            if (!preSolveAnyYielding && postSolveAnyYielding) {
                forcePreconditionerRebuild = true;
            }
        }
    }

    for (double velocityComponent : velocity) {
        if (!std::isfinite(velocityComponent)) {
            return std::unexpected("Crustal plate motion solver produced non-finite velocity");
        }
    }
    if (!rheologyEvaluatedForCurrentVelocity) {
        evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, inputs, stateInOut.plasticDamage, velocity,
                                          configuration, system, workQueue, true);
    }
    if (!finalNonlinearResidualComputed && rightHandSideNormSquared > 0.0) {
        if (!exitedPurelyLinearPicardZero && !systemAssembledForCurrentVelocity) {
            assembleThinShellPlateSystem(surfaceGrid, planetRadiusMeters, inputs, configuration, false, system,
                                         workQueue);
        }
        const double finalResidualNormSquared = computeTangentBlockResidualAndNormSquared(
            system.matrixView(), velocity, system.rightHandSideNewtons, residual, innerProductScratch, workQueue);
        const double finalRelativeResidual = std::sqrt(finalResidualNormSquared / rightHandSideNormSquared);
        if (!std::isfinite(finalRelativeResidual)) {
            return std::unexpected("Crustal plate motion solver produced non-finite nonlinear residual");
        }
        summary.finalRelativeNonlinearResidual = finalRelativeResidual;
        if (finalRelativeResidual == 0.0) {
            summary.terminationStatus = PlateMotionTerminationStatus::exactZeroResidual;
            summary.solverConverged = true;
        }
    }
    updatePlateDamageAndMetrics(surfaceGrid, inputs, system, velocity, durationSeconds, configuration, stateInOut,
                                summary, workQueue);
    return summary;
}

} // namespace derivean::simulation::crustalSurface
