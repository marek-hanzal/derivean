// Cohesive coupled visco-plastic Picard + Anderson AA(4) thin-viscous-sheet plate velocity solver loop (265 lines).
#include "column-tectonics/fn/SolvePlateVelocity.hpp"

#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

PlateVelocityWorkspace& detail::acquireThreadLocalPlateVelocityWorkspace() noexcept {
    thread_local scratchMemory::ManagedThreadLocalScratch<PlateVelocityWorkspace> workspaceScratch{};
    return workspaceScratch.get();
}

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

    PlateVelocityWorkspace& workspace = detail::acquireThreadLocalPlateVelocityWorkspace();
    scratchMemory::ScopedPooledWorkspace<PlateVelocityWorkspace> pooledWorkspace(workspace, cellCount, edgeCount);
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
    // Eisenstat & Walker (1996, SIAM J. Sci. Comput. 17:16-32) & Walker & Ni (2011) inexact linear forcing tolerance:
    // caps pre-AA passes at 4.0e-2 and AA(4) passes at <= 2.0e-2 so Krylov truncation noise stays controlled for
    // Anderson secant differences while avoiding wasted intermediate FPCG sweeps before the final strict 2e-4 solve.
    constexpr double minimumIntermediatePicardTolerance = 5.0e-3;
    constexpr double maximumPreAndersonPicardTolerance = 4.0e-2;
    constexpr double maximumAndersonPicardTolerance = 2.0e-2;
    const std::uint32_t andersonStartIteration = !enableLiveSlabRefresh ? 0U : (useWarmSlabSeed ? 1U : 2U);
    const bool usePreSlabRefreshUnderRelaxation = enableLiveSlabRefresh && !useWarmSlabSeed;
    const std::size_t topologyRuptureThreshold = detail::computeTopologyRuptureRebuildThreshold(edgeCount);

    std::uint32_t totalSolverIterations = 0U;
    std::uint32_t executedPicardIterations = 0U;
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
        ++executedPicardIterations;
        const bool isFinalPicardPass = (picardIteration + 1U == iterationCount);
        const bool enableAndersonAccelerationOnThisPass =
            !isFinalPicardPass && (picardIteration >= andersonStartIteration);
        const double adaptiveIntermediateFactor = (lastRelativeVelocityChange < 2.0e-2) ? 0.20 : 0.25;
        const double maximumIntermediateTolerance =
            enableAndersonAccelerationOnThisPass ? maximumAndersonPicardTolerance : maximumPreAndersonPicardTolerance;
        const double solveTolerance =
            isFinalPicardPass ? plateVelocitySolverRelativeTolerance
                              : std::clamp(adaptiveIntermediateFactor * lastRelativeVelocityChange,
                                           minimumIntermediatePicardTolerance, maximumIntermediateTolerance);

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
            (shiftedEdgesSinceRebuild * 40U > edgeCount) ||
            (allowIntermediatePreconditionerUpdate && preconditionerDegraded) ||
            (isFinalPicardPass && ((shiftedEdgesSinceRebuild * 40U > edgeCount) ||
                                   ((finalMaximumLogViscosityChange > 0.5) && (shiftedEdgesSinceRebuild > 0U))));
        slabRefreshModifiedDrag = false;
        if (shouldRebuildTopology) {
            picardIterationsSinceTopologyBuild = 0U;
        } else {
            ++picardIterationsSinceTopologyBuild;
        }

        detail::snapshotPreconditionerReferenceViscosity(edgeCount, adaptiveEdgeChunkSize, shouldRebuildTopology,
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

        const bool freezeStabilizationWeights = (picardIteration >= 4U) && (lastRelativeVelocityChange < 1.5e-2);
        const PlatePicardEdgeUpdateSummary edgeUpdate = detail::evaluateAndUpdatePlatePicardRheology(
            grid, *strainRateGeometry, picardIteration, isFinalPicardPass, enableAndersonAccelerationOnThisPass,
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
            slabPullConverged = !slabUpdate.significantDragChange &&
                                (slabUpdate.relativeSlabForceChange <= 2.5e-2 ||
                                 (relativeVelocityChange < 3.0e-3 && slabUpdate.relativeSlabForceChange <= 5.0e-2));
            if (slabUpdate.significantDragChange || slabUpdate.relativeSlabForceChange > 0.15) {
                workspace.andersonHistoryCount = 0U;
                workspace.andersonNextSlot = 0U;
                workspace.andersonHasPrevious = false;
            }
            if (picardIteration <= 2U &&
                (slabUpdate.significantDragChange || slabUpdate.relativeSlabForceChange > 0.15)) {
                detail::resetPicardStepHistory(edgeCount, adaptiveEdgeChunkSize, workspace, linearSolverWorkQueue);
                consecutiveConvergedVelocityPasses = 0U;
                continue;
            }
        }

        // Skip remaining intermediate passes only when linear solve, slab-pull forcing, velocity step, AND boundary
        // edge log-viscosities have all converged (jumping straight to the final 2e-4 pass).
        const bool linearPassTightEnough =
            (solveTolerance <= maximumAndersonPicardTolerance) &&
            (report.relativeResidual <= std::max(minimumIntermediatePicardTolerance, 1.05 * solveTolerance));
        if (slabPullConverged && picardIteration >= andersonStartIteration && linearPassTightEnough &&
            relativeVelocityChange < 5.0e-3) {
            ++consecutiveConvergedVelocityPasses;
        } else {
            consecutiveConvergedVelocityPasses = 0U;
        }
        const std::size_t chatteringViscosityEdgeAllowance = std::max<std::size_t>(2U, edgeCount / 1000U);
        const bool nonlinearConverged =
            slabPullConverged && !edgeUpdate.stabilizationWeightsChanged && linearPassTightEnough &&
            ((edgeUpdate.globalMaximumLogChange < 0.05 && relativeVelocityChange < 5.0e-3) ||
             (consecutiveConvergedVelocityPasses >= 2U &&
              (edgeUpdate.globalMaximumLogChange < 0.15 ||
               (edgeUpdate.rootMeanSquareLogChange < 0.035 &&
                (edgeUpdate.globalMaximumLogChange < 0.60 ||
                 edgeUpdate.unconvergedEdgeCount <= chatteringViscosityEdgeAllowance)))) ||
             (consecutiveConvergedVelocityPasses >= 3U && relativeVelocityChange < 4.0e-3 &&
              edgeUpdate.rootMeanSquareLogChange < 0.05 &&
              (edgeUpdate.globalMaximumLogChange < 1.5 ||
               edgeUpdate.unconvergedEdgeCount <= 2U * chatteringViscosityEdgeAllowance)));
        if (nonlinearConverged && picardIteration + 2U < iterationCount) {
            picardIteration = iterationCount - 2U;
        }
    }

    detail::finalizePlateVelocityOutput(grid, adaptiveCellChunkSize, cellChunkCount, totalSolverIterations,
                                        executedPicardIterations, finalLinearRelativeResidual,
                                        finalMaximumLogViscosityChange, maximumTensileStressPascals, workspace, output,
                                        workQueue);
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
