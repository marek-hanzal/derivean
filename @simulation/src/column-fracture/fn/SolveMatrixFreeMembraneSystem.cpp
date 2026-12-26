#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"

#include "column-fracture/fn/MembraneSolverOperators.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnFracture {

MembraneSolveReport solveMatrixFreeMembraneEquilibrium(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellBasalStiffnessNewtonsPerMeter,
    std::span<const double> edgeSpringStiffnessNewtonsPerMeter, MembraneSolverWorkspace& workspace,
    std::uint32_t maximumIterations, double relativeTolerance, core::WorkQueue* workQueue,
    std::span<const double> edgeDamageForCoarsePlates, bool enableRigidPlateCoarsePreconditioner,
    bool rebuildPreconditioner, bool rebuildPreconditionerTopology,
    std::uint32_t minimumRigidPlateMultigridSubdivisionLevel) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U) {
        return {};
    }
    const std::size_t solverChunkSize = detail::computeMembraneSolverChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, solverChunkSize);
    if (workspace.chunkResidualSums.size() != chunkCount) {
        workspace.chunkResidualSums.assign(chunkCount, 0.0);
        workspace.chunkRhoSums.assign(chunkCount, 0.0);
        workspace.chunkMaximumAbsoluteResidual.assign(chunkCount, 0.0);
    }

    // Project 3D tangent inputs (warm-start displacement & right-hand side force) into interleaved 2D coordinates.
    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localNorm{};
            for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto& east = grid.cellEastTangents[cellIndex];
                const auto& north = grid.cellNorthTangents[cellIndex];
                const auto& rightHandSide = workspace.rightHandSideNewtons[cellIndex];
                const double rightHandEast = core::computeDotProduct(rightHandSide, east);
                const double rightHandNorth = core::computeDotProduct(rightHandSide, north);
                workspace.residual[cellIndex] = TangentVector2D{.east = rightHandEast, .north = rightHandNorth};
                world::accumulate(localNorm, rightHandEast * rightHandEast + rightHandNorth * rightHandNorth);

                const auto& initial = workspace.displacementMeters[cellIndex];
                workspace.solution[cellIndex] = TangentVector2D{
                    .east = core::computeDotProduct(initial, east),
                    .north = core::computeDotProduct(initial, north),
                };
            }
            workspace.chunkResidualSums[chunkIndex] = world::combined(localNorm);
        });
    const double rightHandNormSquared = detail::sumChunkReductions(workspace.chunkResidualSums);
    if (!(rightHandNormSquared > 1.0e-30)) {
        if (rebuildPreconditionerTopology) {
            workspace.hasValidMultigridHierarchy = false;
            workspace.coarseSpace.reset();
            workspace.rigidPlateMultigridHierarchy.reset();
            workspace.useRigidPlateMultigrid = false;
        }
        std::fill(workspace.displacementMeters.begin(), workspace.displacementMeters.end(), core::Vector3Double{});
        return MembraneSolveReport{.iterations = 0U, .relativeResidual = 0.0};
    }

    const bool hasValidMultigrid = detail::prepareMembranePreconditioner(
        grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter, edgeDamageForCoarsePlates,
        enableRigidPlateCoarsePreconditioner, rebuildPreconditioner, rebuildPreconditionerTopology, chunkCount,
        workspace, workQueue, minimumRigidPlateMultigridSubdivisionLevel);

    std::uint32_t completedIterations = 0U;
    double finalRelativeResidual = 0.0;
    if (workspace.useRigidPlateMultigrid) {
        const MembraneSolveReport flexibleReport = detail::solveFlexibleMembraneWithRigidPlateMultigrid(
            grid, maximumIterations, relativeTolerance, rightHandNormSquared, workspace, workQueue);
        completedIterations = flexibleReport.iterations;
        finalRelativeResidual = flexibleReport.relativeResidual;
    } else {
        const bool useCoarseSpace = workspace.coarseSpace.isValid;

        // Exact coarse rigid-plate Euler-pole initial correction eliminates global torque imbalance before PCG
        // iteration 1.
        if (useCoarseSpace) {
            detail::applyInitialCoarseRigidPlateCorrection(grid, solverChunkSize, chunkCount, workspace, workQueue);
        }

        (void)detail::applyCompactTangentOperatorAndDot(grid, workspace, workspace.solution, workspace.action,
                                                        workspace.chunkResidualSums, workQueue);

        static_assert(sizeof(TangentVector2D) == 2U * sizeof(double));
        const sphericalMultigrid::TangentBlockMatrixView multigridMatrixView{
            .cellCount = cellCount,
            .diagonalBlocks = workspace.multigridDiagonalBlocks,
            .rowOffsets = workspace.geometry->csrRowOffsets,
            .neighborCells = workspace.geometry->csrNeighborCells,
            .offDiagonalBlocks = workspace.multigridOffDiagonalBlocks,
        };
        const std::span<const double> residualScalars(reinterpret_cast<const double*>(workspace.residual.data()),
                                                      static_cast<std::size_t>(cellCount) * 2U);
        const std::span<double> preconditionedScalars(reinterpret_cast<double*>(workspace.preconditioned.data()),
                                                      static_cast<std::size_t>(cellCount) * 2U);

        // Fused initial residual + (optional 2x2 block-Jacobi) + coarse torque restriction Z^T r_0.
        detail::computeInitialResidualAndCoarseTorque(cellCount, hasValidMultigrid, useCoarseSpace, workspace,
                                                      workQueue);

        const auto evaluatePreconditionedInnerProduct = [&]() -> double {
            double innerProduct = 0.0;
            if (hasValidMultigrid) {
                double maximumAbsoluteResidual = 0.0;
                for (const double value : workspace.chunkMaximumAbsoluteResidual) {
                    maximumAbsoluteResidual = std::max(maximumAbsoluteResidual, value);
                }
                sphericalMultigrid::applyTangentBlockMultigridPreconditioner(
                    multigridMatrixView, workspace.multigridHierarchy, residualScalars, preconditionedScalars,
                    workspace.multigridWorkspace, workQueue, maximumAbsoluteResidual, residualScalars,
                    &workspace.multigridChunkRhoSums);
                innerProduct = detail::sumChunkReductions(workspace.multigridChunkRhoSums);
            } else {
                innerProduct = detail::sumChunkReductions(workspace.chunkRhoSums);
            }
            if (useCoarseSpace) {
                innerProduct += finalizeCoarseRigidPlateCorrectionFromChunks(workspace.coarseSpace, chunkCount);
            }
            return innerProduct;
        };

        double residualNormSquared = detail::sumChunkReductions(workspace.chunkResidualSums);
        const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandNormSquared;

        if (residualNormSquared > toleranceSquared) {
            double rhoCurrent = evaluatePreconditionedInnerProduct();
            detail::initializeSearchDirectionFromPreconditioned(cellCount, useCoarseSpace, workspace, workQueue);

            // Hot PCG loop: hybrid additive (V-cycle multigrid + rigid-plate coarse deflation) on L4+, or fused
            // 3-barrier 2x2 block-Jacobi (+ rigid-plate coarse) on L1-L3.
            for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
                if (!(rhoCurrent > 1.0e-60)) {
                    break;
                }
                const double denominator = detail::applyCompactTangentOperatorAndDot(
                    grid, workspace, workspace.search, workspace.action, workspace.chunkResidualSums, workQueue);
                if (!(denominator > 1.0e-60)) {
                    break;
                }
                const double stepAlpha = rhoCurrent / denominator;

                detail::advanceSolutionResidualAndCoarseTorque(cellCount, hasValidMultigrid, useCoarseSpace, stepAlpha,
                                                               workspace, workQueue);
                completedIterations = iteration + 1U;

                residualNormSquared = detail::sumChunkReductions(workspace.chunkResidualSums);
                if (residualNormSquared <= toleranceSquared) {
                    break;
                }

                const double rhoNext = evaluatePreconditionedInnerProduct();
                const double beta = rhoNext / rhoCurrent;
                rhoCurrent = rhoNext;

                detail::updateSearchDirectionFromPreconditioned(cellCount, useCoarseSpace, beta, workspace, workQueue);
            }
        }
        finalRelativeResidual = std::sqrt(residualNormSquared / rightHandNormSquared);
    }

    // Reconstruct exact 3D tangent displacement/velocity vectors from converged 2D (East, North) coordinates.
    const auto* solutionPointer = workspace.solution.data();
    detail::dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& east = grid.cellEastTangents[cellIndex];
            const auto& north = grid.cellNorthTangents[cellIndex];
            const auto solvedVector = solutionPointer[cellIndex];
            workspace.displacementMeters[cellIndex] = core::Vector3Double{
                east.coordinateX * solvedVector.east + north.coordinateX * solvedVector.north,
                east.coordinateY * solvedVector.east + north.coordinateY * solvedVector.north,
                east.coordinateZ * solvedVector.east + north.coordinateZ * solvedVector.north,
            };
        }
    });

    return MembraneSolveReport{
        .iterations = completedIterations,
        .relativeResidual = finalRelativeResidual,
    };
}

} // namespace derivean::simulation::columnFracture
