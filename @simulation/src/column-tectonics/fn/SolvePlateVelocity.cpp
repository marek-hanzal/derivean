// Cohesive visco-plastic thin-viscous-sheet Picard plate velocity solver driver (270 lines).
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
namespace {

void snapshotPreconditionerReferenceViscosity(std::size_t edgeCount, std::size_t edgeChunkSize,
                                              bool recordTopologyReference, bool recordPreconditionerReference,
                                              PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue) {
    if (!recordTopologyReference && !recordPreconditionerReference) {
        return;
    }
    auto* edgeStates = workspace.picardEdgeState.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double logViscosity = edgeStates[edgeIndex].logEffectiveViscosity;
                if (recordTopologyReference) {
                    edgeStates[edgeIndex].logViscosityAtLastTopologyBuild = logViscosity;
                }
                if (recordPreconditionerReference) {
                    edgeStates[edgeIndex].logViscosityAtLastPreconditionerBuild = logViscosity;
                }
            }
        });
}

void resetPicardStepHistory(std::size_t edgeCount, std::size_t edgeChunkSize, PlateVelocityWorkspace& workspace,
                            core::WorkQueue* workQueue) {
    auto* edgeStates = workspace.picardEdgeState.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                edgeStates[edgeIndex].previousStepLog = 0.0;
            }
        });
}

} // namespace

void solveThinViscousSheetPlateVelocityInto(const planetColumns::PlanetColumns& columns,
                                            std::span<const core::Vector3Double> slabPullForcesNewtons,
                                            PlateVelocitySolveOutput& output, double durationSeconds,
                                            core::WorkQueue* workQueue, bool enableLiveSlabRefresh,
                                            std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter,
                                            bool reusePreviousHierarchyTopology, double elapsedSeconds) {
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
    // Keep L4 and smaller linear Krylov sweeps serial to eliminate WorkQueue spin-barrier overhead while preserving
    // identical deterministic chunk boundaries and exact 1T == NT bitwise parity.
    core::WorkQueue* const linearSolverWorkQueue = (cellCount >= 4096U) ? workQueue : nullptr;

    thread_local PlateVelocityWorkspace workspace{};
    const PlateDrivingForcePreparation drivingForcePreparation = detail::preparePlateDrivingForcesAndWarmStart(
        columns, adaptiveCellChunkSize, cellChunkCount, workspace, workQueue, elapsedSeconds);
    detail::evaluateStaticPlateEdgeRheology(columns, drivingForcePreparation.dryYieldStiffeningMultiplier,
                                            drivingForcePreparation.meanMantleTemperatureKelvin, adaptiveEdgeChunkSize,
                                            workspace, workQueue);
    const detail::InitializedPlateVelocitySystem initializedSystem = detail::initializePlateVelocitySystem(
        grid, *strainRateGeometry, drivingForcePreparation.hasCommittedPlateVelocity, reusePreviousHierarchyTopology,
        stabilizationDurationSeconds, adaptiveEdgeChunkSize, cellChunkCount, edgeChunkCount, workspace, workQueue);

    const bool useWarmSlabSeed = enableLiveSlabRefresh && drivingForcePreparation.hasCommittedPlateVelocity;
    if (useWarmSlabSeed) {
        // Seed initial active-trench slab pull and hinge drag directly from the committed velocity & yield surface so
        // warm-started steps begin near the coupled fixed point without an un-yielded pass-0/1 excursion.
        double seededMaximumSlabLoad = 0.0;
        detail::evaluateSlabPullForces(columns, workspace.refreshedSlabPullForces, seededMaximumSlabLoad,
                                       linearSolverWorkQueue, workspace.edgeEffectiveYieldFraction,
                                       &workspace.refreshedSlabDragStiffness, false,
                                       workspace.membraneWorkspace.displacementMeters, nullptr);
        static_cast<void>(detail::assembleRightHandSideWithSlabPull(
            grid, workspace.refreshedSlabPullForces, workspace.refreshedSlabDragStiffness, false, 1.0,
            adaptiveCellChunkSize, cellChunkCount, workspace, linearSolverWorkQueue));
    } else {
        static_cast<void>(detail::assembleRightHandSideWithSlabPull(
            grid, slabPullForcesNewtons, slabDragStiffnessNewtonsSecondsPerMeter, false, 1.0, adaptiveCellChunkSize,
            cellChunkCount, workspace, linearSolverWorkQueue));
    }

    const std::uint32_t effectiveMaximumIterations =
        std::max(maximumPlateVelocitySolverIterations,
                 static_cast<std::uint32_t>(std::ceil(2.0 * std::sqrt(static_cast<double>(cellCount)))));
    // Eisenstat & Walker (1996, SIAM J. Sci. Comput. 17:16-32) inexact linear forcing tolerance: avoids oversolving
    // early Picard linear systems while viscosity is changing rapidly, tightening smoothly from 1.0e-1 down to 5.0e-3
    // before the final strict 2e-4 linear solve (accepting converged zero-iteration passes at <= solveTolerance).
    constexpr double minimumIntermediatePicardTolerance = 5.0e-3;
    constexpr double maximumIntermediatePicardTolerance = 1.0e-1;
    const std::uint32_t aitkenStartIteration = useWarmSlabSeed ? 2U : (enableLiveSlabRefresh ? 3U : 2U);
    const bool usePreSlabRefreshUnderRelaxation = enableLiveSlabRefresh && !useWarmSlabSeed;
    const std::size_t topologyRuptureThreshold = detail::computeTopologyRuptureRebuildThreshold(edgeCount);

    std::uint32_t totalSolverIterations = 0U;
    std::uint32_t lastLinearSolverIterations = 0U;
    std::uint32_t iterationsAfterLastRefresh = 0U;
    std::uint32_t picardIterationsSinceTopologyBuild = 0U;
    std::uint32_t consecutiveConvergedVelocityPasses = 0U;
    std::size_t shiftedEdgesSinceRebuild = 0U;
    std::size_t shiftedEdgesSinceTopologyBuild = initializedSystem.initialTopologyShiftedEdgeCount;
    std::size_t rupturedEdgesSinceTopologyBuild = initializedSystem.initialTopologyRupturedEdgeCount;
    double finalLinearRelativeResidual = 0.0;
    double finalMaximumLogViscosityChange = 0.0;
    bool slabRefreshModifiedDrag = false;
    bool slabPullConverged = !enableLiveSlabRefresh;
    double lastRelativeVelocityChange = useWarmSlabSeed ? 0.25 : 1.0;
    double maximumTensileStressPascals = 0.0;
    const std::uint32_t iterationCount = std::max(1U, viscoPlasticPicardIterationCount);

    for (std::uint32_t picardIteration = 0U; picardIteration < iterationCount; ++picardIteration) {
        const bool isFinalPicardPass = (picardIteration + 1U == iterationCount);
        const bool useAitkenSecantOnThisPass = !isFinalPicardPass && (picardIteration >= aitkenStartIteration);
        const double solveTolerance =
            isFinalPicardPass ? plateVelocitySolverRelativeTolerance
                              : std::clamp(0.40 * lastRelativeVelocityChange, minimumIntermediatePicardTolerance,
                                           maximumIntermediatePicardTolerance);

        // Separate cheap O(boundaryEdges) in-place Galerkin value refresh from full strength-aggregation topology
        // rebuild while scaling the rupture trigger with edgeCount and pacing consecutive rebuilds unless FPCG slows.
        const bool allowIntermediatePreconditionerUpdate =
            !enableLiveSlabRefresh || useWarmSlabSeed || (picardIteration != 1U);
        const bool allowIntermediateTopologyRebuild =
            allowIntermediatePreconditionerUpdate &&
            (picardIterationsSinceTopologyBuild >= 2U || lastLinearSolverIterations >= 14U);
        const bool topologyRupturedEnough = (rupturedEdgesSinceTopologyBuild >= topologyRuptureThreshold);
        const bool topologyShiftedEnough = (shiftedEdgesSinceTopologyBuild * 24U > edgeCount);
        const bool topologyDegraded =
            (shiftedEdgesSinceTopologyBuild >= topologyRuptureThreshold && lastLinearSolverIterations >= 14U) ||
            (shiftedEdgesSinceTopologyBuild > 0U && lastLinearSolverIterations >= 24U &&
             picardIterationsSinceTopologyBuild >= 3U);
        const bool shouldRebuildTopology = ((picardIteration == 0U) && !initializedSystem.canReuseTopology) ||
                                           (!isFinalPicardPass && allowIntermediateTopologyRebuild &&
                                            (topologyRupturedEnough || topologyShiftedEnough || topologyDegraded)) ||
                                           (isFinalPicardPass && (topologyRupturedEnough || topologyShiftedEnough) &&
                                            (lastLinearSolverIterations >= 12U));
        const bool preconditionerDegraded =
            (shiftedEdgesSinceRebuild > 0U) &&
            (lastLinearSolverIterations >= std::max(10U, iterationsAfterLastRefresh + 4U));
        const bool shouldRefreshPreconditioner =
            (picardIteration == 0U) || shouldRebuildTopology || slabRefreshModifiedDrag ||
            (shiftedEdgesSinceRebuild * 180U > edgeCount) ||
            (allowIntermediatePreconditionerUpdate && preconditionerDegraded) ||
            (isFinalPicardPass && ((shiftedEdgesSinceRebuild * 180U > edgeCount) ||
                                   ((finalMaximumLogViscosityChange > 0.5) && (shiftedEdgesSinceRebuild > 0U))));
        slabRefreshModifiedDrag = false;
        if (shouldRebuildTopology) {
            picardIterationsSinceTopologyBuild = 0U;
        } else {
            ++picardIterationsSinceTopologyBuild;
        }

        snapshotPreconditionerReferenceViscosity(edgeCount, adaptiveEdgeChunkSize, shouldRebuildTopology,
                                                 shouldRefreshPreconditioner, workspace, linearSolverWorkQueue);
        const auto report = columnFracture::solveMatrixFreeMembraneEquilibrium(
            grid, workspace.cellTotalDragStiffness, workspace.edgeViscousStiffness, workspace.membraneWorkspace,
            effectiveMaximumIterations, solveTolerance, linearSolverWorkQueue, workspace.edgeEffectiveYieldFraction,
            true, shouldRefreshPreconditioner, shouldRebuildTopology, 4U);
        totalSolverIterations += report.iterations;
        lastLinearSolverIterations = report.iterations;
        if (shouldRefreshPreconditioner) {
            iterationsAfterLastRefresh = report.iterations;
        }
        finalLinearRelativeResidual = report.relativeResidual;

        const double relativeVelocityChange = detail::clampProjectAndMeasurePicardVelocityChange(
            grid, adaptiveCellChunkSize, cellChunkCount, !isFinalPicardPass, workspace, linearSolverWorkQueue);
        if (!isFinalPicardPass) {
            lastRelativeVelocityChange = relativeVelocityChange;
        }

        const bool freezeStabilizationWeights = (picardIteration >= 4U) && (lastRelativeVelocityChange < 5.0e-3);
        const PlatePicardEdgeUpdateSummary edgeUpdate = detail::evaluateAndUpdatePlatePicardRheology(
            grid, *strainRateGeometry, picardIteration, isFinalPicardPass, useAitkenSecantOnThisPass,
            usePreSlabRefreshUnderRelaxation, stabilizationDurationSeconds, adaptiveEdgeChunkSize, edgeChunkCount,
            workspace, linearSolverWorkQueue, freezeStabilizationWeights);
        finalMaximumLogViscosityChange = edgeUpdate.globalMaximumLogChange;
        shiftedEdgesSinceRebuild = edgeUpdate.shiftedEdgeCount;
        shiftedEdgesSinceTopologyBuild = edgeUpdate.topologyShiftedEdgeCount;
        rupturedEdgesSinceTopologyBuild = edgeUpdate.topologyRupturedEdgeCount;

        if (isFinalPicardPass) {
            maximumTensileStressPascals = edgeUpdate.maximumTensileStressPascals;
            break;
        }

        // Dynamically refresh active subduction slab pull & hinge drag throughout nonlinear Picard iteration with
        // damped fixed-point relaxation while skipping redundant evaluations once slab pull, velocity, and edge yield
        // fractions have settled.
        const bool eligibleForSlabRefresh = enableLiveSlabRefresh && (useWarmSlabSeed || (picardIteration >= 1U));
        const bool shouldRefreshSlabPull =
            eligibleForSlabRefresh && (!slabPullConverged || relativeVelocityChange >= 3.0e-2 ||
                                       (picardIteration <= 2U && edgeUpdate.globalMaximumLogChange >= 0.15));
        if (shouldRefreshSlabPull) {
            double refreshedMaximumSlabLoad = 0.0;
            detail::evaluateSlabPullForces(columns, workspace.refreshedSlabPullForces, refreshedMaximumSlabLoad,
                                           linearSolverWorkQueue, workspace.edgeEffectiveYieldFraction,
                                           &workspace.refreshedSlabDragStiffness, false,
                                           workspace.membraneWorkspace.displacementMeters, nullptr);
            const double slabRelaxationWeight = (picardIteration <= 1U) ? 1.0 : 0.65;
            const detail::SlabRightHandSideUpdate slabUpdate = detail::assembleRightHandSideWithSlabPull(
                grid, workspace.refreshedSlabPullForces, workspace.refreshedSlabDragStiffness, true,
                slabRelaxationWeight, adaptiveCellChunkSize, cellChunkCount, workspace, linearSolverWorkQueue);
            slabRefreshModifiedDrag = slabUpdate.significantDragChange;
            slabPullConverged = (!slabUpdate.significantDragChange && slabUpdate.relativeSlabForceChange <= 1.5e-2);
            if (picardIteration <= 2U &&
                (slabUpdate.significantDragChange || slabUpdate.relativeSlabForceChange > 0.15)) {
                resetPicardStepHistory(edgeCount, adaptiveEdgeChunkSize, workspace, linearSolverWorkQueue);
                consecutiveConvergedVelocityPasses = 0U;
                continue;
            }
        }

        // Skip remaining intermediate passes only when linear solve, slab-pull forcing, velocity step, AND boundary
        // edge log-viscosities have all converged (never early-exit while boundary viscosities are still jumping).
        const bool linearPassTightEnough = (report.relativeResidual <= minimumIntermediatePicardTolerance) &&
                                           (report.iterations > 0U || report.relativeResidual <= solveTolerance);
        if (slabPullConverged && picardIteration >= aitkenStartIteration && linearPassTightEnough &&
            relativeVelocityChange < 4.5e-3) {
            ++consecutiveConvergedVelocityPasses;
        } else {
            consecutiveConvergedVelocityPasses = 0U;
        }
        const bool nonlinearConverged =
            slabPullConverged && !edgeUpdate.stabilizationWeightsChanged && linearPassTightEnough &&
            ((edgeUpdate.globalMaximumLogChange < 0.02 && relativeVelocityChange < 5.0e-3) ||
             (consecutiveConvergedVelocityPasses >= 2U && edgeUpdate.globalMaximumLogChange < 0.08) ||
             (consecutiveConvergedVelocityPasses >= 3U && relativeVelocityChange < 2.5e-3 &&
              edgeUpdate.rootMeanSquareLogChange < 0.045));
        if (nonlinearConverged && picardIteration + 2U < iterationCount) {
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
    std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter, double elapsedSeconds) {
    PlateVelocitySolveOutput output{};
    solveThinViscousSheetPlateVelocityInto(columns, slabPullForcesNewtons, output, durationSeconds, workQueue,
                                           enableLiveSlabRefresh, slabDragStiffnessNewtonsSecondsPerMeter, false,
                                           elapsedSeconds);
    return output;
}

} // namespace derivean::simulation::columnTectonics
