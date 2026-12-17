// Visco-plastic thin-shell plate Picard-PCG solver using portable Google Highway SIMD vector kernels (docs/credits.md).
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"

#include "crustal-surface/fn/ThinShellLinearAlgebra.hpp"
#include "crustal-surface/fn/UpdatePlateDamage.hpp"
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t parallelDegreeChunkSize = 4096U;
constexpr double plasticYieldActivityThreshold = 1.0e-4;

[[nodiscard]] bool hasAnyYieldingTriangle(std::span<const double> trianglePlasticYieldFractions) noexcept {
    for (double yieldFraction : trianglePlasticYieldFractions) {
        if (yieldFraction > plasticYieldActivityThreshold) {
            return true;
        }
    }
    return false;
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
    std::uint32_t lastLinearIterations = 0U;
    double referenceEnergyNorm = 0.0;
    double rightHandSideNormSquared = 0.0;
    bool rheologyEvaluatedForCurrentVelocity = false;
    bool exitedPurelyLinearPicardZero = false;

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
        assembleThinShellPlateSystem(surfaceGrid, planetRadiusMeters, inputs, configuration, picardIteration == 0U,
                                     system, workQueue);

        if (picardIteration == 0U) {
            rightHandSideNormSquared = computeDeterministicInnerProduct(
                system.rightHandSideNewtons, system.rightHandSideNewtons, innerProductScratch, workQueue);
        }
        if (!(rightHandSideNormSquared > 0.0)) {
            std::fill(velocity.begin(), velocity.end(), 0.0);
            summary.picardIterationsCompleted = 1U;
            rheologyEvaluatedForCurrentVelocity = false;
            break;
        }

        const auto matrixView = system.matrixView();
        // Quasi-Newton frozen multigrid preconditioner: build on Picard 0 and reuse across Picard iterations
        // unless linear convergence degrades, while always applying the exact updated visco-plastic operator A(v).
        if (!cachedMultigrid || lastLinearIterations >= 20U) {
            auto multigridResult = sphericalMultigrid::buildTangentBlockMultigridHierarchy(
                matrixView, surfaceGrid.subdivisionLevel, coarseCycleCount, workQueue);
            if (!multigridResult) {
                return std::unexpected(std::move(multigridResult.error()));
            }
            cachedMultigrid = std::move(*multigridResult);
        } else {
            sphericalMultigrid::refreshTangentBlockFinestFloatEntries(matrixView, *cachedMultigrid, workQueue);
        }
        const auto& multigridHierarchy = *cachedMultigrid;

        previousVelocity = velocity;
        lastLinearIterations = 0U;
        const double initialResidualNormSquared = computeTangentBlockResidualAndNormSquared(
            matrixView, velocity, system.rightHandSideNewtons, residual, innerProductScratch, workQueue);
        if (initialResidualNormSquared > linearToleranceSquared * rightHandSideNormSquared) {
            if (picardIteration == 0U) {
                sphericalMultigrid::applyTangentBlockMultigridPreconditioner(
                    matrixView, multigridHierarchy, system.rightHandSideNewtons, preconditionedResidual,
                    multigridWorkspace, workQueue);
                referenceEnergyNorm = computeDeterministicInnerProduct(
                    system.rightHandSideNewtons, preconditionedResidual, innerProductScratch, workQueue);
            }
            sphericalMultigrid::applyTangentBlockMultigridPreconditioner(
                matrixView, multigridHierarchy, residual, preconditionedResidual, multigridWorkspace, workQueue);
            searchDirection = preconditionedResidual;
            double currentEnergyNorm =
                computeDeterministicInnerProduct(residual, preconditionedResidual, innerProductScratch, workQueue);
            const double baselineEnergyNorm = std::max({referenceEnergyNorm, currentEnergyNorm, 1.0e-300});
            const double targetEnergyNorm = linearToleranceSquared * baselineEnergyNorm;

            for (std::uint32_t linearIteration = 0U;
                 linearIteration < maximumLinearIterations && currentEnergyNorm > targetEnergyNorm; ++linearIteration) {
                const double denominator = multiplyTangentBlockOperatorAndInnerProduct(
                    matrixView, searchDirection, operatorProduct, innerProductScratch, workQueue);
                if (!(denominator > 0.0) || !std::isfinite(denominator)) {
                    break;
                }
                const double stepLength = currentEnergyNorm / denominator;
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
                        const auto nextVelocity =
                            highway::MulAdd(stepVector, highway::LoadU(doubleTag, directionData + index),
                                            highway::LoadU(doubleTag, velocityData + index));
                        const auto nextResidual =
                            highway::NegMulAdd(stepVector, highway::LoadU(doubleTag, productData + index),
                                               highway::LoadU(doubleTag, residualData + index));
                        highway::StoreU(nextVelocity, doubleTag, velocityData + index);
                        highway::StoreU(nextResidual, doubleTag, residualData + index);
                    }
                    for (; index < end; ++index) {
                        velocityData[index] += stepLength * directionData[index];
                        residualData[index] -= stepLength * productData[index];
                    }
                });
                sphericalMultigrid::applyTangentBlockMultigridPreconditioner(
                    matrixView, multigridHierarchy, residual, preconditionedResidual, multigridWorkspace, workQueue);
                const double nextEnergyNorm =
                    computeDeterministicInnerProduct(residual, preconditionedResidual, innerProductScratch, workQueue);
                ++lastLinearIterations;
                ++summary.totalLinearSolverIterations;
                if (!(nextEnergyNorm > 0.0) || !std::isfinite(nextEnergyNorm)) {
                    break;
                }
                const double directionScale = nextEnergyNorm / currentEnergyNorm;
                sphericalMultigrid::updateConjugateGradientSearchDirection(preconditionedResidual, directionScale,
                                                                           searchDirection, workQueue);
                currentEnergyNorm = nextEnergyNorm;
            }
        }

        rheologyEvaluatedForCurrentVelocity = false;
        if (picardIteration > 0U) {
            double deltaSquared = 0.0;
            double velocitySquared = 0.0;
            relaxPlateVelocityAndComputeNorms(previousVelocity, velocity, innerProductScratch, deltaSquared,
                                              velocitySquared, workQueue);
            summary.picardIterationsCompleted = picardIteration + 1U;
            if (velocitySquared > 0.0 &&
                std::sqrt(deltaSquared / velocitySquared) <= configuration.picardRelativeVelocityTolerance) {
                break;
            }
        } else {
            summary.picardIterationsCompleted = 1U;
            // Re-evaluate rheology at the newly solved velocity before testing whether the shell is purely linear;
            // checking stale pre-solve yield fractions would prematurely exit Picard 0 from a zero initial guess.
            evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, inputs, stateInOut.plasticDamage,
                                              velocity, configuration, system, workQueue, true);
            rheologyEvaluatedForCurrentVelocity = true;
            const bool postSolveAnyYielding = hasAnyYieldingTriangle(system.trianglePlasticYieldFractions);
            if (!preSolveAnyYielding && !postSolveAnyYielding) {
                exitedPurelyLinearPicardZero = true;
                break;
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
    if (rightHandSideNormSquared > 0.0) {
        if (!exitedPurelyLinearPicardZero) {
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
    }
    updatePlateDamageAndMetrics(surfaceGrid, inputs, system, velocity, durationSeconds, configuration, stateInOut,
                                summary, workQueue);
    return summary;
}

} // namespace derivean::simulation::crustalSurface
