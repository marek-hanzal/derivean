// Cohesive coupled thin-viscous-sheet tectonics subcycle driver (322 lines).
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/EvaluateSecularPlateKinematics.hpp"
#include "column-tectonics/fn/RefreshSubcycleWaterLoadedElevation.hpp"
#include "column-tectonics/fn/SolvePlateVelocity.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "column-tectonics/fn/SynchronizeAdvectedEdgeDamage.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "column-tectonics/schema/ColumnTectonicsStepScratch.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

std::expected<ColumnTectonicsStepSummary, std::string> evolveColumnTectonics(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue, ColumnSurfaceResurfacingOutput* surfaceResurfacingOut, bool refreshIsostasy) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column tectonics evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column tectonics evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column tectonics evolution cancelled");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    ColumnTectonicsStepSummary summary{};
    if (surfaceResurfacingOut != nullptr) {
        surfaceResurfacingOut->cellStepResurfacingFraction.assign(cellCount, 0.0F);
        surfaceResurfacingOut->cellStepEruptiveBurialMeters.assign(cellCount, 0.0F);
    }

    thread_local scratchMemory::ManagedThreadLocalScratch<ColumnTectonicsStepScratch> tectonicsScratchHolder{};
    ColumnTectonicsStepScratch& tectonicsScratch = tectonicsScratchHolder.get();
    scratchMemory::ScopedPooledWorkspace<ColumnTectonicsStepScratch> pooledTectonicsScratch(tectonicsScratch, cellCount,
                                                                                            edgeCount);
    auto& slabPullForcesNewtons = tectonicsScratch.slabPullForcesNewtons;
    auto& slabDragStiffnessNewtonsSecondsPerMeter = tectonicsScratch.slabDragStiffnessNewtonsSecondsPerMeter;
    auto& velocityOutput = tectonicsScratch.velocityOutput;
    auto& chunkMaximumStress = tectonicsScratch.chunkMaximumStress;
    auto& chunkMaximumStrainRate = tectonicsScratch.chunkMaximumStrainRate;

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunkSize);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    chunkMaximumStress.assign(cellChunkCount, 0.0);
    chunkMaximumStrainRate.assign(cellChunkCount, 0.0);
    tectonicsScratch.chunkNewlyFractured.assign(edgeChunkCount, 0U);
    tectonicsScratch.chunkActiveDamaged.assign(edgeChunkCount, 0U);
    tectonicsScratch.chunkMaximumDamage.assign(edgeChunkCount, 0.0);

    const double authoritativeWaterVolumeCubicMeters =
        detail::computeAuthoritativeLiquidWaterVolumeCubicMeters(columns, workQueue);
    const double intervalBeginSeconds = interval.beginSeconds.toDouble();
    // Sub-geological quasi-static secular plate flow (dt <= 10 yr << 210 kyr Maxwell time): keep committed velocity,
    // strain rate, and slab pull continuous and integrate O(dt) damage, advection, and magmatism without Picard jitter.
    if (detail::canUseQuasiStaticSecularPlateFlow(columns, durationSeconds)) {
        detail::executeQuasiStaticSecularTectonicsStep(
            columns, durationSeconds, *compactGeometry, edgeChunkSize, edgeChunkCount, refreshIsostasy,
            tectonicsScratch, summary, workQueue, surfaceResurfacingOut, intervalBeginSeconds + 0.5 * durationSeconds);
        return summary;
    }

    // Refresh coupled plate velocity & isostasy whenever a step would advect crust across > 1.25 cell widths
    // (Kaus theta = 1.0 free-surface stabilization remains unconditionally L-stable up to 2 Myr; TVD crustal advection
    // independently substeps at crustalAdvectionCflNumber = 0.36 inside each coupled subcycle, and even-split slicing
    // avoids tiny tail solves).
    constexpr double maximumVelocityRefreshFluxDisplacement = 1.25;
    const std::uint32_t minimumStabilizedSubcycles =
        static_cast<std::uint32_t>(std::max(1.0, std::ceil(durationSeconds / maximumKausStabilizationDurationSeconds)));
    const std::uint32_t maximumCoupledTectonicSubcycles = std::max(16U, minimumStabilizedSubcycles * 4U);

    double remainingDurationSeconds = durationSeconds;
    double subcycleBeginSeconds = intervalBeginSeconds;
    double predictedMaximumCellFluxRatePerSecond = 0.0;
    bool subcycleElevationWaterLoaded = false;
    scratchMemory::ScopedPooledVector<double> savedFinalAuthoritativeElevationScratch(
        authoritativeWaterVolumeCubicMeters > 0.0 ? cellCount : 0U);
    auto& savedFinalAuthoritativeElevation = savedFinalAuthoritativeElevationScratch.get();
    savedFinalAuthoritativeElevation.clear();
    for (std::uint32_t subcycle = 0U; subcycle < maximumCoupledTectonicSubcycles && remainingDurationSeconds > 0.0;
         ++subcycle) {
        // 1. Refresh Archimedes negative-buoyancy slab loads; skip the redundant pre-Picard trench-force pass when a
        //    committed plate velocity already exists, because solveThinViscousSheetPlateVelocityInto warm-seeds trench
        //    pull and hinge drag directly from the committed velocity and yield surface.
        bool hasCommittedPlateVelocity = false;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (columns.plateVelocityEastMetersPerSecond[cellIndex] != 0.0 ||
                columns.plateVelocityNorthMetersPerSecond[cellIndex] != 0.0) {
                hasCommittedPlateVelocity = true;
                break;
            }
        }
        double subcycleMaximumSlabLoad = 0.0;
        if (hasCommittedPlateVelocity) {
            subcycleMaximumSlabLoad = detail::recomputeColumnSlabPullBuoyancyLoads(columns, workQueue);
        } else {
            detail::evaluateSlabPullForces(columns, slabPullForcesNewtons, subcycleMaximumSlabLoad, workQueue, {},
                                           &slabDragStiffnessNewtonsSecondsPerMeter, true, {}, &columns, false);
        }
        summary.maximumSlabPullLoadKilogramsPerSquareMeter =
            std::max(summary.maximumSlabPullLoadKilogramsPerSquareMeter, subcycleMaximumSlabLoad);

        // Estimate CFL-bounded subcycle duration before solving so Kaus (2010) theta = 1.0 free-surface stabilization
        // matches the actual subcycle duration (avoiding 6-7x over-damping when fast plates shrink the subcycle) while
        // preserving subcycleDurationSeconds <= stabilizationStepSeconds for unconditional L-stability.
        if (subcycle == 0U && hasCommittedPlateVelocity) {
            predictedMaximumCellFluxRatePerSecond =
                detail::computeCommittedPlateMaximumCellFluxRatePerSecond(columns, *compactGeometry);
        }

        const std::uint32_t remainingSubcyclesAfterCurrent = (maximumCoupledTectonicSubcycles - 1U) - subcycle;
        const auto computeCourantBoundedSubcycleDuration = [&](double maximumCellFluxRatePerSecond,
                                                               double upperBoundSeconds) noexcept -> double {
            double plannedDurationSeconds = std::min(remainingDurationSeconds, upperBoundSeconds);
            const double predictedFluxDisplacement = maximumCellFluxRatePerSecond * remainingDurationSeconds;
            if (remainingSubcyclesAfterCurrent > 0U &&
                predictedFluxDisplacement > maximumVelocityRefreshFluxDisplacement) {
                const double fluxLimitedDurationSeconds =
                    maximumVelocityRefreshFluxDisplacement / std::max(maximumCellFluxRatePerSecond, 1.0e-30);
                const double targetSubcycleDurationSeconds =
                    std::min(plannedDurationSeconds, fluxLimitedDurationSeconds);
                const std::uint32_t desiredSubcycleCount = static_cast<std::uint32_t>(
                    std::clamp(std::ceil(remainingDurationSeconds / std::max(targetSubcycleDurationSeconds, 1.0)), 1.0,
                               static_cast<double>(remainingSubcyclesAfterCurrent + 1U)));
                const double evenSplitDurationSeconds =
                    remainingDurationSeconds / static_cast<double>(desiredSubcycleCount);
                const double tailStabilizationBudgetSeconds =
                    static_cast<double>(remainingSubcyclesAfterCurrent) *
                    (0.999999999999 * maximumKausStabilizationDurationSeconds);
                const double minimumDurationToPreserveTailStabilitySeconds = std::min(
                    plannedDurationSeconds, std::max(0.0, remainingDurationSeconds - tailStabilizationBudgetSeconds));
                plannedDurationSeconds = std::clamp(
                    evenSplitDurationSeconds, minimumDurationToPreserveTailStabilitySeconds, plannedDurationSeconds);
            }
            return plannedDurationSeconds;
        };

        // 2. Solve unified visco-plastic Picard thin-viscous-sheet plate velocities in the exact zero-net-torque frame.
        double stabilizationStepSeconds =
            (predictedMaximumCellFluxRatePerSecond > 0.0)
                ? std::min(std::min(remainingDurationSeconds, maximumKausStabilizationDurationSeconds),
                           1.10 * computeCourantBoundedSubcycleDuration(predictedMaximumCellFluxRatePerSecond,
                                                                        maximumKausStabilizationDurationSeconds))
                : std::min(remainingDurationSeconds, maximumKausStabilizationDurationSeconds);
        const std::span<const core::Vector3Double> initialSlabPullSpan =
            hasCommittedPlateVelocity ? std::span<const core::Vector3Double>{}
                                      : std::span<const core::Vector3Double>(slabPullForcesNewtons);
        const std::span<const double> initialSlabDragSpan =
            hasCommittedPlateVelocity ? std::span<const double>{}
                                      : std::span<const double>(slabDragStiffnessNewtonsSecondsPerMeter);
        const double velocitySolveMidpointElapsedSeconds = subcycleBeginSeconds + 0.5 * stabilizationStepSeconds;
        solveThinViscousSheetPlateVelocityInto(columns, initialSlabPullSpan, velocityOutput, stabilizationStepSeconds,
                                               workQueue, true, initialSlabDragSpan, subcycle > 0U,
                                               velocitySolveMidpointElapsedSeconds);
        summary.velocitySolverIterations += velocityOutput.solverIterations;
        summary.picardIterations += velocityOutput.picardIterations;
        ++summary.velocitySolveCount;

        // On cold starts without a prior velocity estimate, re-solve from cold start with the shorter Courant-bounded
        // stabilization horizon if fast plate speeds shrink the actual subcycle below half of the initial horizon
        // (eliminating Kaus over-damping).
        double subcycleDurationSeconds = computeCourantBoundedSubcycleDuration(
            velocityOutput.maximumCellFluxRatePerSecond, stabilizationStepSeconds);
        if (!hasCommittedPlateVelocity && subcycle == 0U && subcycleDurationSeconds < 0.50 * stabilizationStepSeconds &&
            std::isfinite(velocityOutput.finalLinearRelativeResidual) &&
            velocityOutput.finalLinearRelativeResidual <= 1.0e-2) {
            stabilizationStepSeconds = subcycleDurationSeconds;
            solveThinViscousSheetPlateVelocityInto(columns, initialSlabPullSpan, velocityOutput,
                                                   stabilizationStepSeconds, workQueue, true, initialSlabDragSpan,
                                                   false, subcycleBeginSeconds + 0.5 * stabilizationStepSeconds);
            summary.velocitySolverIterations += velocityOutput.solverIterations;
            summary.picardIterations += velocityOutput.picardIterations;
            ++summary.velocitySolveCount;
            subcycleDurationSeconds = computeCourantBoundedSubcycleDuration(velocityOutput.maximumCellFluxRatePerSecond,
                                                                            stabilizationStepSeconds);
        }
        predictedMaximumCellFluxRatePerSecond = velocityOutput.maximumCellFluxRatePerSecond;

        summary.maximumPlateSpeedMetersPerSecond =
            std::max(summary.maximumPlateSpeedMetersPerSecond, velocityOutput.maximumPlateSpeedMetersPerSecond);
        summary.maximumTensileStressPascals =
            std::max(summary.maximumTensileStressPascals, velocityOutput.maximumTensileStressPascals);
        if (!std::isfinite(velocityOutput.finalLinearRelativeResidual) ||
            velocityOutput.finalLinearRelativeResidual > 1.0e-2) {
            return std::unexpected("Thin-viscous-sheet plate velocity linear solver failed to converge");
        }
        if (cancellation.stop_requested()) {
            return std::unexpected("Column tectonics evolution cancelled");
        }

        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                double localMaximumStress = 0.0;
                double localMaximumStrainRate = 0.0;
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const auto& velocity = velocityOutput.plateVelocity3dMetersPerSecond[cellIndex];
                    const double velocityEast = core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
                    const double velocityNorth = core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
                    columns.plateVelocityEastMetersPerSecond[cellIndex] = velocityEast;
                    columns.plateVelocityNorthMetersPerSecond[cellIndex] = velocityNorth;

                    double peakStress = 0.0;
                    double peakStrainRate = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        peakStress = std::max(peakStress, velocityOutput.edgeEffectiveStressPascals[edgeIndex]);
                        peakStrainRate =
                            std::max(peakStrainRate, velocityOutput.edgeTectonicStrainRatePerSecond[edgeIndex]);
                    }
                    columns.strainRatePerSecond[cellIndex] = peakStrainRate;
                    localMaximumStress = std::max(localMaximumStress, peakStress);
                    localMaximumStrainRate = std::max(localMaximumStrainRate, peakStrainRate);
                }
                chunkMaximumStress[chunkIndex] = localMaximumStress;
                chunkMaximumStrainRate[chunkIndex] = localMaximumStrainRate;
            });

        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
            summary.maximumTectonicStressPascals =
                std::max(summary.maximumTectonicStressPascals, chunkMaximumStress[chunkIndex]);
            summary.maximumStrainRatePerSecond =
                std::max(summary.maximumStrainRatePerSecond, chunkMaximumStrainRate[chunkIndex]);
        }

        // 3. Integrate nonlinear Zener-pinned plastic strain-weakening damage & thermal/cratonic healing ODE
        //    at the subcycle fault configuration BEFORE multi-substep advection.
        tectonicsScratch.previousBrittleDamage = columns.brittleDamage;
        updateAdvectedPlateDamage(columns, velocityOutput.edgePlasticStrainRatePerSecond, subcycleDurationSeconds,
                                  workQueue);

        // 4. Strictly conservative CFL-substepped TVD crustal advection, Bird (1991) lower-crustal spreading (bounded
        //    jointly by advective and parabolic lower-crustal diffusion CFL), ridge basalt emplacement, and one-sided
        //    convergent edge subduction + Katz (2003) hydrous arc differentiation.
        const double subcycleMidpointElapsedSeconds = subcycleBeginSeconds + 0.5 * subcycleDurationSeconds;
        const double maximumLowerCrustDiffusionRatePerSecond = computeMaximumLowerCrustDiffusionRatePerSecond(
            columns, *compactGeometry, workQueue, subcycleMidpointElapsedSeconds);
        const double advectionSubsteps = std::ceil(
            (velocityOutput.maximumCellFluxRatePerSecond * subcycleDurationSeconds) / crustalAdvectionCflNumber);
        const double diffusionSubsteps =
            std::min(std::ceil((maximumLowerCrustDiffusionRatePerSecond * subcycleDurationSeconds) /
                               lowerCrustDiffusionCflNumber),
                     static_cast<double>(maximumLowerCrustDiffusionSubsteps));
        const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
            std::max(advectionSubsteps, diffusionSubsteps), 1.0, static_cast<double>(maximumCrustalAdvectionSubsteps)));
        summary.advectionSubsteps += substepCount;
        advectAndDifferentiateCrustalColumns(
            columns, velocityOutput.edgeNormalVelocityMetersPerSecond, subcycleDurationSeconds, substepCount, summary,
            workQueue, velocityOutput.edgeRiftOpeningFactor, surfaceResurfacingOut, subcycleMidpointElapsedSeconds,
            velocityOutput.edgeConvergenceMetersPerSecond, velocityOutput.edgeYieldFraction);

        // 5. Summarize derived geometric-mean edge damage and newly fractured edges from advected brittleDamage.
        detail::synchronizeAdvectedEdgeDamage(columns, *compactGeometry, edgeChunkSize, edgeChunkCount,
                                              tectonicsScratch, summary, workQueue);

        subcycleBeginSeconds += subcycleDurationSeconds;
        remainingDurationSeconds -= subcycleDurationSeconds;
        // Refresh Airy+Pratt elevation and transient equilibrium subcycle ocean water load (preserving authoritative
        // waterMassKilograms) between coupled subcycles and before final slab-pull polarity evaluation; authoritative
        // water-consistent isostasy is restored cleanly on exit without recomputing full isostasy a second time.
        if (refreshIsostasy || remainingDurationSeconds > 0.0) {
            planetColumns::computeColumnIsostasy(columns, workQueue);
            subcycleElevationWaterLoaded = false;
            if (authoritativeWaterVolumeCubicMeters > 0.0) {
                if (remainingDurationSeconds <= 0.0) {
                    savedFinalAuthoritativeElevation.assign(columns.elevationMeters.begin(),
                                                            columns.elevationMeters.end());
                }
                detail::refreshSubcycleWaterLoadedElevation(columns, authoritativeWaterVolumeCubicMeters,
                                                            tectonicsScratch.subcycleDryElevationMeters, workQueue);
                subcycleElevationWaterLoaded = true;
            }
        }
    }

    // 6. Refresh trench flexural slab-pull forces/directions from the FINAL post-transport, post-isostasy state
    //    passing converged edgeEffectiveYieldFraction so downstream column flexure receives the true active trench
    //    force rather than a pre-advection or yield-lagged fraction.
    double finalMaximumSlabLoad = 0.0;
    computeSlabPullForces(columns, slabPullForcesNewtons, finalMaximumSlabLoad, workQueue,
                          velocityOutput.edgeYieldFraction);
    summary.maximumSlabPullLoadKilogramsPerSquareMeter =
        std::max(summary.maximumSlabPullLoadKilogramsPerSquareMeter, finalMaximumSlabLoad);

    // Always restore authoritative isostasy consistent with columns.waterMassKilograms before exit so downstream
    // hydrosphere re-leveling never sees a transient subcycle water-load mismatch.
    if (subcycleElevationWaterLoaded) {
        if (savedFinalAuthoritativeElevation.size() == cellCount) {
            columns.elevationMeters.assign(savedFinalAuthoritativeElevation.begin(),
                                           savedFinalAuthoritativeElevation.end());
        } else {
            planetColumns::computeColumnIsostasy(columns, workQueue);
        }
    }

    return summary;
}

} // namespace derivean::simulation::columnTectonics
