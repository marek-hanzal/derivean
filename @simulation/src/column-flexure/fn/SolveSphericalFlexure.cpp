#include "column-flexure/fn/SolveSphericalFlexure.hpp"

#include "column-flexure/fn/SphericalFlexureInternal.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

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
    // Keep L4 and smaller biharmonic Krylov sweeps serial to eliminate WorkQueue spin-barrier overhead while
    // preserving identical deterministic chunk boundaries and exact 1T == NT bitwise parity.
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

        // Sweep A: moment_i = (D_i / A_i) * (L * input)_i (branchless 6-slot unroll; pentagon slot 5 has weight 0.0).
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

        // Sweep B: output_i = (L * moment)_i + f_i * input_i, fused with deterministic chunked dot product
        // (input . output).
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

    const auto computeResidualAndPreconditioned = [&]() -> double {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localResidual{};
                world::CompensatedSum localRho{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double residualValue = rightHandSideNewtons[cellIndex] - workspace.action[cellIndex];
                    const double preconditionedValue = workspace.inverseDiagonal[cellIndex] * residualValue;
                    workspace.residual[cellIndex] = residualValue;
                    workspace.preconditioned[cellIndex] = preconditionedValue;
                    workspace.search[cellIndex] = preconditionedValue;
                    world::accumulate(localResidual, residualValue * residualValue);
                    world::accumulate(localRho, residualValue * preconditionedValue);
                }
                workspace.chunkPrimarySums[chunkIndex] = world::combined(localResidual);
                workspace.chunkSecondarySums[chunkIndex] = world::combined(localRho);
            });
        return planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
    };

    // Initial residual r_0 = b - K * w_0 and initial Jacobi preconditioned search direction.
    (void)applyBiharmonicOperatorAndDot(downwardDeflectionMeters, workspace.action);
    double residualNormSquared = computeResidualAndPreconditioned();
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandNormSquared;

    // Deterministic Airy fallback when warm-started residual exceeds the local-Airy candidate w_airy = b_i / f_i.
    if (useWarmStart && (!std::isfinite(residualNormSquared) || residualNormSquared > toleranceSquared)) {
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
            residualNormSquared = computeResidualAndPreconditioned();
        } else {
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, solverWorkQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        workspace.preconditioned[cellIndex] = workspace.search[cellIndex];
                    }
                });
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
        double rhoCurrent = planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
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
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, solverWorkQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localResidual{};
                    world::CompensatedSum localRho{};
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        downwardDeflectionMeters[cellIndex] += stepAlpha * workspace.search[cellIndex];
                        const double residualValue =
                            workspace.residual[cellIndex] - stepAlpha * workspace.action[cellIndex];
                        const double preconditionedValue = workspace.inverseDiagonal[cellIndex] * residualValue;
                        workspace.residual[cellIndex] = residualValue;
                        workspace.preconditioned[cellIndex] = preconditionedValue;
                        world::accumulate(localResidual, residualValue * residualValue);
                        world::accumulate(localRho, residualValue * preconditionedValue);
                    }
                    workspace.chunkPrimarySums[chunkIndex] = world::combined(localResidual);
                    workspace.chunkSecondarySums[chunkIndex] = world::combined(localRho);
                });
            completedIterations = iteration + 1U;

            residualNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
            if (!std::isfinite(residualNormSquared) || residualNormSquared <= toleranceSquared) {
                break;
            }
            const double rhoNext = planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
            const double beta = rhoNext / rhoCurrent;
            if (!std::isfinite(beta)) {
                break;
            }
            rhoCurrent = rhoNext;

            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, solverWorkQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        workspace.search[cellIndex] =
                            workspace.preconditioned[cellIndex] + beta * workspace.search[cellIndex];
                    }
                });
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
