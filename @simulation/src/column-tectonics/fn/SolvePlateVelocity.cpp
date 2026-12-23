#include "column-tectonics/fn/SolvePlateVelocity.hpp"

#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

void solveThinViscousSheetPlateVelocityInto(const planetColumns::PlanetColumns& columns,
                                            std::span<const core::Vector3Double> slabPullForcesNewtons,
                                            PlateVelocitySolveOutput& output, double durationSeconds,
                                            core::WorkQueue* workQueue, bool enableLiveSlabRefresh,
                                            std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t adaptiveCellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t adaptiveEdgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, adaptiveCellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, adaptiveEdgeChunkSize);
    const auto strainRateGeometry = acquireStaticStrainRateGeometry(grid);
    const double stabilizationDurationSeconds =
        std::min(std::max(0.0, durationSeconds), maximumKausStabilizationDurationSeconds);

    thread_local PlateVelocityWorkspace workspace{};
    const PlateDrivingForcePreparation drivingForcePreparation = detail::preparePlateDrivingForcesAndWarmStart(
        columns, adaptiveCellChunkSize, cellChunkCount, workspace, workQueue);
    (void)detail::assembleRightHandSideWithSlabPull(grid, slabPullForcesNewtons,
                                                    slabDragStiffnessNewtonsSecondsPerMeter, false,
                                                    adaptiveCellChunkSize, cellChunkCount, workspace, workQueue);
    detail::evaluateStaticPlateEdgeRheology(columns, drivingForcePreparation.dryYieldStiffeningMultiplier,
                                            adaptiveEdgeChunkSize, workspace, workQueue);
    detail::initializePlateVelocitySystem(grid, *strainRateGeometry, drivingForcePreparation.hasCommittedPlateVelocity,
                                          stabilizationDurationSeconds, adaptiveEdgeChunkSize, cellChunkCount,
                                          edgeChunkCount, workspace, workQueue);

    const std::uint32_t effectiveMaximumIterations =
        std::max(maximumPlateVelocitySolverIterations,
                 static_cast<std::uint32_t>(std::ceil(2.0 * std::sqrt(static_cast<double>(cellCount)))));
    // Eisenstat & Walker (1996, SIAM J. Sci. Comput. 17:16-32) inexact linear forcing tolerance: avoids oversolving
    // early Picard linear systems while viscosity is changing rapidly, tightening smoothly from 1e-1 down to 5e-3
    // before the final strict 2e-4 linear solve.
    constexpr double minimumIntermediatePicardTolerance = 5.0e-3;
    constexpr double maximumIntermediatePicardTolerance = 1.0e-1;
    const std::uint32_t aitkenStartIteration = enableLiveSlabRefresh ? 3U : 2U;

    std::uint32_t totalSolverIterations = 0U;
    std::uint32_t lastLinearSolverIterations = 0U;
    std::uint32_t consecutiveConvergedVelocityPasses = 0U;
    std::size_t shiftedEdgesSinceRebuild = 0U;
    std::size_t shiftedEdgesSinceTopologyBuild = 0U;
    double finalLinearRelativeResidual = 0.0;
    double finalMaximumLogViscosityChange = 0.0;
    bool slabRefreshModifiedDrag = false;
    double lastRelativeVelocityChange = 1.0;
    double maximumTensileStressPascals = 0.0;
    const std::uint32_t iterationCount = std::max(1U, viscoPlasticPicardIterationCount);

    for (std::uint32_t picardIteration = 0U; picardIteration < iterationCount; ++picardIteration) {
        const bool isFinalPicardPass = (picardIteration + 1U == iterationCount);
        const bool useAitkenSecantOnThisPass = !isFinalPicardPass && (picardIteration >= aitkenStartIteration);
        const double solveTolerance =
            isFinalPicardPass ? plateVelocitySolverRelativeTolerance
                              : std::clamp(0.25 * lastRelativeVelocityChange, minimumIntermediatePicardTolerance,
                                           maximumIntermediatePicardTolerance);

        // Separate cheap in-place Galerkin value refresh from full aggregation topology rebuild: rebuild topology on
        // pass 0, when a mid-Picard slab-drag refresh shifts > 0.25% of cells by > 2x, or when > 8% of edges shift
        // > 0.75 log-units since the last topology build; refresh coarse values in place whenever > 2% shifted
        // (including pass 1 after initial yielding), PCG >= 8, or before the final 2e-4 solve after large shifts.
        const bool allowIntermediateTopologyRebuild = !enableLiveSlabRefresh || (picardIteration != 1U);
        const bool shouldRebuildTopology =
            (picardIteration == 0U) || (picardIteration == 2U && slabRefreshModifiedDrag) ||
            (allowIntermediateTopologyRebuild && (shiftedEdgesSinceTopologyBuild * 12U > edgeCount));
        const bool shouldRefreshPreconditioner =
            shouldRebuildTopology || (shiftedEdgesSinceRebuild * 50U > edgeCount) ||
            (allowIntermediateTopologyRebuild && (lastLinearSolverIterations >= 8U)) ||
            (isFinalPicardPass && finalMaximumLogViscosityChange > 0.5);
        if (shouldRebuildTopology) {
            std::copy(workspace.edgeLogEffectiveViscosity.begin(), workspace.edgeLogEffectiveViscosity.end(),
                      workspace.edgeLogViscosityAtLastTopologyBuild.begin());
        }
        if (shouldRefreshPreconditioner) {
            std::copy(workspace.edgeLogEffectiveViscosity.begin(), workspace.edgeLogEffectiveViscosity.end(),
                      workspace.edgeLogViscosityAtLastPreconditionerBuild.begin());
        }
        const auto report = columnFracture::solveMatrixFreeMembraneEquilibrium(
            grid, workspace.cellTotalDragStiffness, workspace.edgeViscousStiffness, workspace.membraneWorkspace,
            effectiveMaximumIterations, solveTolerance, workQueue, workspace.edgeEffectiveYieldFraction, true,
            shouldRefreshPreconditioner, shouldRebuildTopology);
        totalSolverIterations += report.iterations;
        lastLinearSolverIterations = report.iterations;
        finalLinearRelativeResidual = report.relativeResidual;

        detail::clampAndProjectPlateVelocity(grid, adaptiveCellChunkSize, workspace, workQueue);

        double relativeVelocityChange = 0.0;
        if (!isFinalPicardPass) {
            relativeVelocityChange = detail::computeRelativePicardVelocityChange(cellCount, adaptiveCellChunkSize,
                                                                                 cellChunkCount, workspace, workQueue);
            lastRelativeVelocityChange = relativeVelocityChange;
        }

        const PlatePicardEdgeUpdateSummary edgeUpdate = detail::evaluateAndUpdatePlatePicardRheology(
            grid, *strainRateGeometry, picardIteration, isFinalPicardPass, useAitkenSecantOnThisPass,
            enableLiveSlabRefresh, stabilizationDurationSeconds, adaptiveEdgeChunkSize, edgeChunkCount, workspace,
            workQueue);
        finalMaximumLogViscosityChange = edgeUpdate.globalMaximumLogChange;
        shiftedEdgesSinceRebuild = edgeUpdate.shiftedEdgeCount;
        shiftedEdgesSinceTopologyBuild = edgeUpdate.topologyShiftedEdgeCount;

        if (isFinalPicardPass) {
            maximumTensileStressPascals = edgeUpdate.maximumTensileStressPascals;
            break;
        }

        // Engage newly yielded subduction trenches mid-Picard without mutating columns.plateVelocity* or
        // columns.slabPull* prior to Picard convergence; reset per-edge Aitken step history cleanly after RHS update.
        if (enableLiveSlabRefresh && picardIteration == 1U) {
            double refreshedMaximumSlabLoad = 0.0;
            detail::evaluateSlabPullForces(columns, workspace.refreshedSlabPullForces, refreshedMaximumSlabLoad,
                                           workQueue, workspace.edgeEffectiveYieldFraction,
                                           &workspace.refreshedSlabDragStiffness, false,
                                           workspace.membraneWorkspace.displacementMeters, nullptr);
            slabRefreshModifiedDrag = detail::assembleRightHandSideWithSlabPull(
                grid, workspace.refreshedSlabPullForces, workspace.refreshedSlabDragStiffness, true,
                adaptiveCellChunkSize, cellChunkCount, workspace, workQueue);
            std::fill(workspace.edgePreviousStepLog.begin(), workspace.edgePreviousStepLog.end(), 0.0);
            continue;
        }

        // Skip remaining intermediate passes once either log-viscosity converged globally (< 0.02) OR global L2
        // velocity converged (< 0.40%) across two consecutive post-slab-refresh passes.
        if (picardIteration >= aitkenStartIteration && relativeVelocityChange < 4.0e-3) {
            ++consecutiveConvergedVelocityPasses;
        } else {
            consecutiveConvergedVelocityPasses = 0U;
        }
        const bool nonlinearConverged =
            (edgeUpdate.globalMaximumLogChange < 0.02) || (consecutiveConvergedVelocityPasses >= 2U);
        if (nonlinearConverged && picardIteration + 2U < iterationCount &&
            (!enableLiveSlabRefresh || picardIteration >= 2U)) {
            picardIteration = iterationCount - 2U;
        }
    }

    detail::finalizePlateVelocityOutput(grid, adaptiveCellChunkSize, cellChunkCount, totalSolverIterations,
                                        finalLinearRelativeResidual, finalMaximumLogViscosityChange,
                                        maximumTensileStressPascals, workspace, output, workQueue);
}

PlateVelocitySolveOutput solveThinViscousSheetPlateVelocity(
    const planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> slabPullForcesNewtons,
    double durationSeconds, core::WorkQueue* workQueue, bool enableLiveSlabRefresh,
    std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter) {
    PlateVelocitySolveOutput output{};
    solveThinViscousSheetPlateVelocityInto(columns, slabPullForcesNewtons, output, durationSeconds, workQueue,
                                           enableLiveSlabRefresh, slabDragStiffnessNewtonsSecondsPerMeter);
    return output;
}

} // namespace derivean::simulation::columnTectonics
