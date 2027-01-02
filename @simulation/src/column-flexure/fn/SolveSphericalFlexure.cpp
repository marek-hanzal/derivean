// Cohesive spherical elastic biharmonic flexure PCG solver (343 lines): solves (L diag(D/A) L + diag(f)) w = b with
// factored screened-Helmholtz 2-V-cycle SPD multigrid preconditioning, Highway 1.4.0 SIMD PCG kernels, exact
// zero-mean constant-mode warm-start projection, and 1T == NT deterministic chunked reductions.
#include "column-flexure/fn/SolveSphericalFlexure.hpp"

#include "column-flexure/fn/FlexureMultigridPreconditioner.hpp"
#include "column-flexure/fn/SphericalFlexureInternal.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::columnFlexure {

FlexureSolveReport solveSphericalElasticFlexure(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> flexuralRigidityNewtonMeters,
    double foundationDensityTimesGravityNewtonsPerCubicMeter, std::span<const double> rightHandSideNewtons,
    std::vector<double>& downwardDeflectionMeters, SphericalFlexureWorkspace& workspace,
    std::uint32_t maximumIterations, double relativeTolerance, core::WorkQueue* workQueue, bool warmStartFromDeflection,
    std::span<const double> membraneStiffnessNewtonsPerCubicMeter,
    std::span<const double> perColumnFoundationStiffnessNewtonsPerCubicMeter) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U) {
        downwardDeflectionMeters.clear();
        return {};
    }
    core::WorkQueue* const solverWorkQueue = (cellCount >= 4096U) ? workQueue : nullptr;
    const double foundationStiffnessDensity = std::max(foundationDensityTimesGravityNewtonsPerCubicMeter, 1.0e-12);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    workspace.resize(cellCount, chunkCount);
    const bool useWarmStart = warmStartFromDeflection && downwardDeflectionMeters.size() == cellCount;
    if (downwardDeflectionMeters.size() != cellCount) {
        downwardDeflectionMeters.assign(cellCount, 0.0);
    }

    const auto laplacianGeometry = sphericalMultigrid::acquireCompactScalarLaplacianGeometry(grid);
    double rightHandNormSquared = 0.0;
    const auto preparationStatus = detail::prepareSphericalFlexureSystem(
        *laplacianGeometry, cellCount, chunkSize, flexuralRigidityNewtonMeters, foundationStiffnessDensity,
        rightHandSideNewtons, membraneStiffnessNewtonsPerCubicMeter, perColumnFoundationStiffnessNewtonsPerCubicMeter,
        useWarmStart, downwardDeflectionMeters, workspace, solverWorkQueue, rightHandNormSquared);
    if (preparationStatus == detail::FlexureSystemPreparationStatus::InvalidInput) {
        return FlexureSolveReport{
            .iterations = 0U,
            .relativeResidual = std::numeric_limits<double>::quiet_NaN(),
            .converged = false,
        };
    }
    if (preparationStatus == detail::FlexureSystemPreparationStatus::SolvedDirectly) {
        return FlexureSolveReport{.iterations = 0U, .relativeResidual = 0.0, .converged = true};
    }

    const auto* cells = laplacianGeometry->cells.data();
    const double* bendingWeightPointer = workspace.bendingWeightNewtonsPerMeter.data();
    const double* foundationPointer = workspace.foundationStiffnessNewtonsPerMeter.data();

    auto applyBiharmonicOperatorAndDot = [&](std::span<const double> input, std::span<double> output) -> double {
        const double* inputPointer = input.data();
        double* momentPointer = workspace.bendingMoment.data();
        double* outputPointer = output.data();

        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const auto& cell = cells[cellIndex];
                    const double selfValue = inputPointer[cellIndex];
                    double laplacianValue = cell.geometricDiagonalSum * selfValue;
                    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                        laplacianValue -=
                            cell.geometricEdgeFactors[slot] * inputPointer[cell.neighborCellIndices[slot]];
                    }
                    momentPointer[cellIndex] = bendingWeightPointer[cellIndex] * laplacianValue;
                }
            });

        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localDot{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const auto& cell = cells[cellIndex];
                    const double selfMoment = momentPointer[cellIndex];
                    double bendingForce = cell.geometricDiagonalSum * selfMoment;
                    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                        bendingForce -= cell.geometricEdgeFactors[slot] * momentPointer[cell.neighborCellIndices[slot]];
                    }
                    const double selfInput = inputPointer[cellIndex];
                    const double totalForce = bendingForce + foundationPointer[cellIndex] * selfInput;
                    outputPointer[cellIndex] = totalForce;
                    world::accumulate(localDot, selfInput * totalForce);
                }
                workspace.chunkPrimarySums[chunkIndex] = world::combined(localDot);
            });
        return planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
    };

    const auto computeResidualAndNormSquared = [&]() -> double {
        const double* rightHandPointer = rightHandSideNewtons.data();
        const double* actionPointer = workspace.action.data();
        double* residualPointer = workspace.residual.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localResidual{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double residualValue = rightHandPointer[cellIndex] - actionPointer[cellIndex];
                    residualPointer[cellIndex] = residualValue;
                    world::accumulate(localResidual, residualValue * residualValue);
                }
                workspace.chunkPrimarySums[chunkIndex] = world::combined(localResidual);
            });
        return planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
    };

    if (useWarmStart) {
        // Because 1^T (L diag(c) L) = 0 identically, every exact solution satisfies sum(f_i * w_i) == sum(b_i).
        // Projecting out the constant zero-mean offset stored in committed flexuralDeflectionMeters restores w*
        // directly (exact 0-iteration idempotence on unchanged loads and cleaner warm starts across deep-time steps).
        const double* rightHandPointer = rightHandSideNewtons.data();
        double* deflectionPointer = downwardDeflectionMeters.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localForceBalanceError{};
                world::CompensatedSum localFoundationSum{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double foundationValue = foundationPointer[cellIndex];
                    world::accumulate(localForceBalanceError,
                                      rightHandPointer[cellIndex] - foundationValue * deflectionPointer[cellIndex]);
                    world::accumulate(localFoundationSum, foundationValue);
                }
                workspace.chunkPrimarySums[chunkIndex] = world::combined(localForceBalanceError);
                workspace.chunkSecondarySums[chunkIndex] = world::combined(localFoundationSum);
            });
        const double totalFoundation = planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
        if (std::isfinite(totalFoundation) && totalFoundation > 0.0) {
            const double constantShift =
                planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums) / totalFoundation;
            if (std::isfinite(constantShift) && constantShift != 0.0) {
                planetColumns::dispatchDeterministicChunks(
                    cellCount, chunkSize, solverWorkQueue,
                    [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                            deflectionPointer[cellIndex] += constantShift;
                        }
                    });
            }
        }
    }

    (void)applyBiharmonicOperatorAndDot(downwardDeflectionMeters, workspace.action);
    double residualNormSquared = computeResidualAndNormSquared();
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandNormSquared;

    // Guard Airy fallback matvec behind a significant warm-start mismatch (> 0.25 * ||b||^2).
    if (useWarmStart && (!std::isfinite(residualNormSquared) || residualNormSquared > 0.25 * rightHandNormSquared)) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    workspace.preconditioned[cellIndex] =
                        rightHandSideNewtons[cellIndex] / foundationPointer[cellIndex];
                }
            });
        (void)applyBiharmonicOperatorAndDot(workspace.preconditioned, workspace.action);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localAiryResidual{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double airyResidual = rightHandSideNewtons[cellIndex] - workspace.action[cellIndex];
                    world::accumulate(localAiryResidual, airyResidual * airyResidual);
                }
                workspace.chunkPrimarySums[chunkIndex] = world::combined(localAiryResidual);
            });
        const double airyResidualNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
        if (!std::isfinite(residualNormSquared) ||
            (std::isfinite(airyResidualNormSquared) && airyResidualNormSquared < residualNormSquared)) {
            downwardDeflectionMeters.assign(workspace.preconditioned.begin(), workspace.preconditioned.end());
            residualNormSquared = computeResidualAndNormSquared();
        }
    }

    std::uint32_t completedIterations = 0U;
    if (!std::isfinite(residualNormSquared)) {
        return FlexureSolveReport{
            .iterations = 0U,
            .relativeResidual = std::numeric_limits<double>::quiet_NaN(),
            .converged = false,
        };
    }

    if (residualNormSquared > toleranceSquared) {
        sphericalMultigrid::ScalarMatrixView helmholtzView{};
        const bool useMultigridPreconditioner = detail::prepareFlexureMultigridPreconditioner(
            grid, *laplacianGeometry, chunkSize, workspace, solverWorkQueue, helmholtzView);

        const auto applyPreconditionerAndDot = [&]() -> double {
            if (useMultigridPreconditioner) {
                sphericalMultigrid::applyScalarMultigridPreconditioner(
                    helmholtzView, *workspace.helmholtzHierarchy, workspace.residual, workspace.helmholtzIntermediate,
                    workspace.helmholtzWorkspace, solverWorkQueue);
                sphericalMultigrid::applyScalarMultigridPreconditioner(
                    helmholtzView, *workspace.helmholtzHierarchy, workspace.helmholtzIntermediate,
                    workspace.preconditioned, workspace.helmholtzWorkspace, solverWorkQueue);
                const double* residualPointer = workspace.residual.data();
                const double* preconditionedPointer = workspace.preconditioned.data();
                planetColumns::dispatchDeterministicChunks(
                    cellCount, chunkSize, solverWorkQueue,
                    [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                        namespace highway = hwy::HWY_NAMESPACE;
                        const highway::ScalableTag<double> doubleTag;
                        const std::size_t laneCount = highway::Lanes(doubleTag);
                        world::CompensatedSum localRho{};
                        planetColumns::HighwayCompensatedAccumulator rhoAccumulator(doubleTag);
                        std::size_t cellIndex = beginIndex;
                        if (laneCount <= 16U) {
                            for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                                rhoAccumulator.accumulate(
                                    highway::Mul(highway::LoadU(doubleTag, residualPointer + cellIndex),
                                                 highway::LoadU(doubleTag, preconditionedPointer + cellIndex)));
                            }
                            rhoAccumulator.flushInto(localRho);
                        }
                        for (; cellIndex < endIndex; ++cellIndex) {
                            world::accumulate(localRho, residualPointer[cellIndex] * preconditionedPointer[cellIndex]);
                        }
                        workspace.chunkSecondarySums[chunkIndex] = world::combined(localRho);
                    });
                return planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
            }
            const double* residualPointer = workspace.residual.data();
            const double* inverseDiagonalPointer = workspace.inverseDiagonal.data();
            double* preconditionedPointer = workspace.preconditioned.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, solverWorkQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localRho{};
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double residualValue = residualPointer[cellIndex];
                        const double preconditionedValue = inverseDiagonalPointer[cellIndex] * residualValue;
                        preconditionedPointer[cellIndex] = preconditionedValue;
                        world::accumulate(localRho, residualValue * preconditionedValue);
                    }
                    workspace.chunkSecondarySums[chunkIndex] = world::combined(localRho);
                });
            return planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
        };

        double rhoCurrent = applyPreconditionerAndDot();
        workspace.search.assign(workspace.preconditioned.begin(), workspace.preconditioned.end());

        for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
            if (!std::isfinite(rhoCurrent) || !(rhoCurrent > 1.0e-60)) {
                break;
            }
            const double denominator = applyBiharmonicOperatorAndDot(workspace.search, workspace.action);
            if (!std::isfinite(denominator) || !(denominator > 1.0e-60)) {
                break;
            }
            const double stepAlpha = rhoCurrent / denominator;
            if (!std::isfinite(stepAlpha)) {
                break;
            }
            double* deflectionPointer = downwardDeflectionMeters.data();
            const double* searchPointer = workspace.search.data();
            const double* actionPointer = workspace.action.data();
            double* residualPointer = workspace.residual.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, solverWorkQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    namespace highway = hwy::HWY_NAMESPACE;
                    const highway::ScalableTag<double> doubleTag;
                    const std::size_t laneCount = highway::Lanes(doubleTag);
                    const auto alphaVector = highway::Set(doubleTag, stepAlpha);
                    const auto negativeAlphaVector = highway::Set(doubleTag, -stepAlpha);
                    world::CompensatedSum localResidual{};
                    planetColumns::HighwayCompensatedAccumulator residualAccumulator(doubleTag);
                    std::size_t cellIndex = beginIndex;
                    if (laneCount <= 16U) {
                        for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                            const auto nextDeflection =
                                highway::MulAdd(alphaVector, highway::LoadU(doubleTag, searchPointer + cellIndex),
                                                highway::LoadU(doubleTag, deflectionPointer + cellIndex));
                            highway::StoreU(nextDeflection, doubleTag, deflectionPointer + cellIndex);
                            const auto nextResidual = highway::MulAdd(
                                negativeAlphaVector, highway::LoadU(doubleTag, actionPointer + cellIndex),
                                highway::LoadU(doubleTag, residualPointer + cellIndex));
                            highway::StoreU(nextResidual, doubleTag, residualPointer + cellIndex);
                            residualAccumulator.accumulate(highway::Mul(nextResidual, nextResidual));
                        }
                        residualAccumulator.flushInto(localResidual);
                    }
                    for (; cellIndex < endIndex; ++cellIndex) {
                        deflectionPointer[cellIndex] += stepAlpha * searchPointer[cellIndex];
                        const double residualValue = residualPointer[cellIndex] - stepAlpha * actionPointer[cellIndex];
                        residualPointer[cellIndex] = residualValue;
                        world::accumulate(localResidual, residualValue * residualValue);
                    }
                    workspace.chunkPrimarySums[chunkIndex] = world::combined(localResidual);
                });
            completedIterations = iteration + 1U;

            residualNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
            if (!std::isfinite(residualNormSquared) || residualNormSquared <= toleranceSquared) {
                break;
            }
            const double rhoNext = applyPreconditionerAndDot();
            const double beta = rhoNext / rhoCurrent;
            if (!std::isfinite(beta)) {
                break;
            }
            rhoCurrent = rhoNext;

            sphericalMultigrid::updateConjugateGradientSearchDirection(workspace.preconditioned, beta, workspace.search,
                                                                       solverWorkQueue);
        }
    }

    const double finalRelativeResidual = std::isfinite(residualNormSquared) && residualNormSquared >= 0.0
                                             ? std::sqrt(residualNormSquared / rightHandNormSquared)
                                             : std::numeric_limits<double>::quiet_NaN();
    const bool converged = std::isfinite(finalRelativeResidual) && (finalRelativeResidual <= relativeTolerance);
    return FlexureSolveReport{
        .iterations = completedIterations,
        .relativeResidual = finalRelativeResidual,
        .converged = converged,
    };
}

} // namespace derivean::simulation::columnFlexure
