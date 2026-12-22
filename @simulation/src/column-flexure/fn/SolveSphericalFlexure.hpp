// Cohesive parallel matrix-free SPD biharmonic spherical flexure solver (292 lines): solves
//   [L * diag(D_i / A_i) * L + diag(A_i * (rho_m * g + k_mem,i))] * w = b
// on VoronoiSphereGrid via exact-diagonal Jacobi-PCG reusing cached CompactScalarLaplacianGeometry, with optional
// local shallow-shell (l >> 1) diagonal approximation k_mem = E_eff * T_e / R^2 to Turcotte, Willemann, Haxby &
// Norberry (1981) Eq. 11 preserving variational SPD structure under spatially variable D(x), T_e(x) (<= 7% membrane
// stiffness error for l >= 4, +33% at l = 2 for nu = 1/3, non-vanishing at l = 1). The discrete Laplacian satisfies
// 1^T L = 0 (zero net bending force), so sum A_i * (rho_m * g + k_mem,i) * w_i = sum b_i (exact zero-mean elevation
// departure is restored in EvolveColumnFlexure.cpp Pass 4), with zero-rigidity fast path and bitwise 1T == NT parity.
#pragma once

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnFlexure {

struct FlexureSolveReport {
    std::uint32_t iterations = 0U;
    double relativeResidual = 0.0;
};

struct SphericalFlexureWorkspace {
    std::vector<double> bendingWeightNewtonsPerMeter; // D_i / A_i [N/m]
    std::vector<double> foundationStiffnessNewtonsPerMeter;
    std::vector<double> inverseDiagonal;
    std::vector<double> residual;
    std::vector<double> preconditioned;
    std::vector<double> search;
    std::vector<double> bendingMoment;
    std::vector<double> action;
    std::vector<double> chunkPrimarySums;
    std::vector<double> chunkSecondarySums;

    void resize(std::uint32_t cellCount, std::size_t chunkCount) {
        if (bendingWeightNewtonsPerMeter.size() != cellCount) {
            bendingWeightNewtonsPerMeter.resize(cellCount);
            foundationStiffnessNewtonsPerMeter.resize(cellCount);
            inverseDiagonal.resize(cellCount);
            residual.resize(cellCount);
            preconditioned.resize(cellCount);
            search.resize(cellCount);
            bendingMoment.resize(cellCount);
            action.resize(cellCount);
        }
        if (chunkPrimarySums.size() != chunkCount) {
            chunkPrimarySums.resize(chunkCount);
            chunkSecondarySums.resize(chunkCount);
        }
    }
};

// Solves the variational SPD spherical thin-shell biharmonic flexure system for downward deflection w [m]:
//   (L * diag(D_i / A_i) * L + diag(A_i * (rho_m * g + k_mem,i))) * w = rightHandSideNewtons
// where (L u)_i = sum_{e=(i,j)} (L_e / d_e) * (u_i - u_j) = -A_i * (nabla^2 u)_i satisfies 1^T L = 0 (zero net bending
// force, giving sum A_i * (rho_m * g + k_mem,i) * w_i = sum b_i), and optional k_mem,i = E_eff * T_e / R^2 is the local
// shallow-shell (l >> 1) diagonal approximation to Turcotte, Willemann, Haxby & Norberry (1981) Eq. 11 preserving
// variational SPD structure under spatially variable D(x), T_e(x) (<= 7% error for l >= 4, +33% at l = 2 for nu = 1/3,
// non-vanishing at l = 1). Bitwise 1T == NT deterministic, strictly SPD for any D_i >= 0 and k_mem,i >= 0, exact
// local-isostasy limit when max(D_i) == 0 and k_mem,i == 0.
[[nodiscard]] inline FlexureSolveReport solveSphericalElasticFlexure(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> flexuralRigidityNewtonMeters,
    double foundationDensityTimesGravityNewtonsPerCubicMeter, std::span<const double> rightHandSideNewtons,
    std::vector<double>& downwardDeflectionMeters, SphericalFlexureWorkspace& workspace,
    std::uint32_t maximumIterations = maximumFlexureSolverIterations,
    double relativeTolerance = flexureSolverRelativeTolerance, core::WorkQueue* workQueue = nullptr,
    bool warmStartFromDeflection = false, std::span<const double> membraneStiffnessNewtonsPerCubicMeter = {}) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U) {
        downwardDeflectionMeters.clear();
        return {};
    }
    const double foundationStiffnessDensity = std::max(foundationDensityTimesGravityNewtonsPerCubicMeter, 1.0e-12);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    workspace.resize(cellCount, chunkCount);
    const bool useWarmStart = warmStartFromDeflection && downwardDeflectionMeters.size() == cellCount;
    if (downwardDeflectionMeters.size() != cellCount) {
        downwardDeflectionMeters.assign(cellCount, 0.0);
    }

    const auto laplacianGeometry = sphericalMultigrid::acquireCompactScalarLaplacianGeometry(grid);
    const auto* cells = laplacianGeometry->cells.data();
    assert(membraneStiffnessNewtonsPerCubicMeter.empty() || membraneStiffnessNewtonsPerCubicMeter.size() == cellCount);
    const bool hasMembraneStiffness =
        !membraneStiffnessNewtonsPerCubicMeter.empty() && membraneStiffnessNewtonsPerCubicMeter.size() == cellCount;
    const double* membraneStiffnessPointer =
        hasMembraneStiffness ? membraneStiffnessNewtonsPerCubicMeter.data() : nullptr;

    // Pass 1: Precompute D_i / A_i, foundation + membrane diagonal A_i * (rho_m * g + k_mem,i), and check if bending
    // rigidity is nonzero anywhere.
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRigidity = 0.0;
            world::CompensatedSum localRightHandNorm{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double area = std::max(cells[cellIndex].cellAreaSquareMeters, 1.0);
                const double rigidity = std::max(flexuralRigidityNewtonMeters[cellIndex], 0.0);
                const double membraneStiffnessDensity =
                    hasMembraneStiffness ? std::max(membraneStiffnessPointer[cellIndex], 0.0) : 0.0;
                workspace.bendingWeightNewtonsPerMeter[cellIndex] = rigidity / area;
                workspace.foundationStiffnessNewtonsPerMeter[cellIndex] =
                    area * (foundationStiffnessDensity + membraneStiffnessDensity);
                localMaximumRigidity = std::max(localMaximumRigidity, rigidity);
                const double rightHandValue = rightHandSideNewtons[cellIndex];
                world::accumulate(localRightHandNorm, rightHandValue * rightHandValue);
            }
            workspace.chunkSecondarySums[chunkIndex] = localMaximumRigidity;
            workspace.chunkPrimarySums[chunkIndex] = world::combined(localRightHandNorm);
        });

    const double rightHandNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
    if (!(rightHandNormSquared > 1.0e-30)) {
        std::fill(downwardDeflectionMeters.begin(), downwardDeflectionMeters.end(), 0.0);
        return FlexureSolveReport{.iterations = 0U, .relativeResidual = 0.0};
    }

    double globalMaximumRigidity = 0.0;
    for (const double value : workspace.chunkSecondarySums) {
        globalMaximumRigidity = std::max(globalMaximumRigidity, value);
    }
    if (!(globalMaximumRigidity > 0.0)) {
        // Exact local isostasy limit (zero elastic rigidity): direct diagonal division in 0 PCG iterations.
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    downwardDeflectionMeters[cellIndex] =
                        rightHandSideNewtons[cellIndex] / workspace.foundationStiffnessNewtonsPerMeter[cellIndex];
                }
            });
        return FlexureSolveReport{.iterations = 0U, .relativeResidual = 0.0};
    }

    // Pass 2: Compute exact diagonal of K = L * diag(c) * L + diag(f):
    //   K_ii = f_i + c_i * (sum_s g_is)^2 + sum_s c_{j_s} * g_is^2
    // and initialize local-Airy warm start w_0 = b_i / f_i.
    const double* bendingWeightPointer = workspace.bendingWeightNewtonsPerMeter.data();
    const double* foundationPointer = workspace.foundationStiffnessNewtonsPerMeter.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& cell = cells[cellIndex];
                const double selfDiagonalSum = cell.geometricDiagonalSum;
                double diagonal =
                    foundationPointer[cellIndex] + bendingWeightPointer[cellIndex] * selfDiagonalSum * selfDiagonalSum;
                for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                    const double factor = cell.geometricEdgeFactors[slot];
                    diagonal += bendingWeightPointer[cell.neighborCellIndices[slot]] * factor * factor;
                }
                workspace.inverseDiagonal[cellIndex] = diagonal > 1.0e-30 ? (1.0 / diagonal) : 0.0;
                if (!useWarmStart) {
                    downwardDeflectionMeters[cellIndex] =
                        rightHandSideNewtons[cellIndex] / foundationPointer[cellIndex];
                }
            }
        });

    auto applyBiharmonicOperatorAndDot = [&](std::span<const double> input, std::span<double> output) -> double {
        const double* inputPointer = input.data();
        double* momentPointer = workspace.bendingMoment.data();
        double* outputPointer = output.data();

        // Sweep A: moment_i = (D_i / A_i) * (L * input)_i (branchless 6-slot unroll; pentagon slot 5 has weight 0.0).
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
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

        // Sweep B: output_i = (L * moment)_i + f_i * input_i, fused with deterministic chunked dot product (input .
        // output).
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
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

    // Initial residual r_0 = b - K * w_0 and initial Jacobi preconditioned search direction.
    (void)applyBiharmonicOperatorAndDot(downwardDeflectionMeters, workspace.action);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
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

    double residualNormSquared = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandNormSquared;
    std::uint32_t completedIterations = 0U;

    if (residualNormSquared > toleranceSquared) {
        double rhoCurrent = planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
        for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
            if (!(rhoCurrent > 1.0e-60)) {
                break;
            }
            const double denominator = applyBiharmonicOperatorAndDot(workspace.search, workspace.action);
            if (!(denominator > 1.0e-60)) {
                break;
            }
            const double stepAlpha = rhoCurrent / denominator;
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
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
            if (residualNormSquared <= toleranceSquared) {
                break;
            }
            const double rhoNext = planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
            const double beta = rhoNext / rhoCurrent;
            rhoCurrent = rhoNext;

            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        workspace.search[cellIndex] =
                            workspace.preconditioned[cellIndex] + beta * workspace.search[cellIndex];
                    }
                });
        }
    }

    return FlexureSolveReport{
        .iterations = completedIterations,
        .relativeResidual = std::sqrt(residualNormSquared / rightHandNormSquared),
    };
}

} // namespace derivean::simulation::columnFlexure
