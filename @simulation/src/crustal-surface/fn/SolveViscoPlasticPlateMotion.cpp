#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"

#include "crustal-surface/fn/ThinShellLinearAlgebra.hpp"
#include "crustal-surface/fn/UpdatePlateDamage.hpp"
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t parallelDegreeChunkSize = 16384U;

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

    for (std::uint32_t picardIteration = 0U; picardIteration < maximumPicard; ++picardIteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Crustal plate motion solver cancelled");
        }
        evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, inputs, stateInOut.plasticDamage, velocity,
                                          configuration, system, workQueue);
        assembleThinShellPlateSystem(surfaceGrid, planetRadiusMeters, inputs, configuration, picardIteration == 0U,
                                     system, workQueue);

        const double rightHandSideNormSquared = computeDeterministicInnerProduct(
            system.rightHandSideNewtons, system.rightHandSideNewtons, innerProductScratch, workQueue);
        if (!(rightHandSideNormSquared > 0.0)) {
            std::fill(velocity.begin(), velocity.end(), 0.0);
            summary.picardIterationsCompleted = 1U;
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
        }
        const auto& multigridHierarchy = *cachedMultigrid;

        previousVelocity = velocity;
        multiplyTangentBlockOperator(matrixView, velocity, operatorProduct, workQueue);
        dispatchDegreeRanges(degreeCount, workQueue, [&](std::size_t begin, std::size_t end) noexcept {
            for (std::size_t index = begin; index < end; ++index) {
                residual[index] = system.rightHandSideNewtons[index] - operatorProduct[index];
            }
        });

        lastLinearIterations = 0U;
        const double initialResidualNormSquared =
            computeDeterministicInnerProduct(residual, residual, innerProductScratch, workQueue);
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
                multiplyTangentBlockOperator(matrixView, searchDirection, operatorProduct, workQueue);
                const double denominator =
                    computeDeterministicInnerProduct(searchDirection, operatorProduct, innerProductScratch, workQueue);
                if (!(denominator > 0.0) || !std::isfinite(denominator)) {
                    break;
                }
                const double stepLength = currentEnergyNorm / denominator;
                dispatchDegreeRanges(degreeCount, workQueue, [&](std::size_t begin, std::size_t end) noexcept {
                    for (std::size_t index = begin; index < end; ++index) {
                        velocity[index] += stepLength * searchDirection[index];
                        residual[index] -= stepLength * operatorProduct[index];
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
                dispatchDegreeRanges(degreeCount, workQueue, [&](std::size_t begin, std::size_t end) noexcept {
                    for (std::size_t index = begin; index < end; ++index) {
                        searchDirection[index] =
                            preconditionedResidual[index] + directionScale * searchDirection[index];
                    }
                });
                currentEnergyNorm = nextEnergyNorm;
            }
        }

        if (picardIteration > 0U) {
            dispatchDegreeRanges(degreeCount, workQueue, [&](std::size_t begin, std::size_t end) noexcept {
                for (std::size_t index = begin; index < end; ++index) {
                    const double relaxed = 0.75 * velocity[index] + 0.25 * previousVelocity[index];
                    operatorProduct[index] = relaxed - previousVelocity[index];
                    velocity[index] = relaxed;
                }
            });
            const double deltaSquared =
                computeDeterministicInnerProduct(operatorProduct, operatorProduct, innerProductScratch, workQueue);
            const double velocitySquared =
                computeDeterministicInnerProduct(velocity, velocity, innerProductScratch, workQueue);
            summary.picardIterationsCompleted = picardIteration + 1U;
            if (velocitySquared > 0.0 &&
                std::sqrt(deltaSquared / velocitySquared) <= configuration.picardRelativeVelocityTolerance) {
                break;
            }
        } else {
            summary.picardIterationsCompleted = 1U;
            // On a linear purely viscous shell with zero plastic yielding, Picard 0 is already exact.
            bool anyYielding = false;
            for (double yieldFraction : system.trianglePlasticYieldFractions) {
                if (yieldFraction > 1.0e-4) {
                    anyYielding = true;
                    break;
                }
            }
            if (!anyYielding) {
                break;
            }
        }
    }

    evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, inputs, stateInOut.plasticDamage, velocity,
                                      configuration, system, workQueue);
    updatePlateDamageAndMetrics(surfaceGrid, inputs, system, velocity, durationSeconds, configuration, stateInOut,
                                summary, workQueue);
    return summary;
}

} // namespace derivean::simulation::crustalSurface
