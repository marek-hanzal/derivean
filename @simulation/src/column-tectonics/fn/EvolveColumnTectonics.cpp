// Cohesive coupled column-tectonics subcycle driver (260 lines): orchestrates slab pull, visco-plastic plate
// velocity, plastic damage evolution, TVD crustal advection/differentiation, edge damage sync, and Airy+Pratt
// isostasy across Kaus-stabilized coupled subcycles.
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/SolvePlateVelocity.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

std::expected<ColumnTectonicsStepSummary, std::string> evolveColumnTectonics(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue, ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) {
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

    struct ColumnTectonicsStepScratch {
        std::vector<core::Vector3Double> slabPullForcesNewtons;
        std::vector<double> slabDragStiffnessNewtonsSecondsPerMeter;
        PlateVelocitySolveOutput velocityOutput;
        std::vector<double> chunkMaximumStress;
        std::vector<double> chunkMaximumStrainRate;
        std::vector<std::uint32_t> chunkNewlyFractured;
        std::vector<std::uint32_t> chunkActiveDamaged;
        std::vector<double> chunkMaximumDamage;
    };

    thread_local ColumnTectonicsStepScratch tectonicsScratch{};
    auto& slabPullForcesNewtons = tectonicsScratch.slabPullForcesNewtons;
    auto& slabDragStiffnessNewtonsSecondsPerMeter = tectonicsScratch.slabDragStiffnessNewtonsSecondsPerMeter;
    auto& velocityOutput = tectonicsScratch.velocityOutput;
    auto& chunkMaximumStress = tectonicsScratch.chunkMaximumStress;
    auto& chunkMaximumStrainRate = tectonicsScratch.chunkMaximumStrainRate;
    auto& chunkNewlyFractured = tectonicsScratch.chunkNewlyFractured;
    auto& chunkActiveDamaged = tectonicsScratch.chunkActiveDamaged;
    auto& chunkMaximumDamage = tectonicsScratch.chunkMaximumDamage;

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunkSize);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const auto* edgeEndpointsPointer = compactGeometry->edgeEndpoints.data();
    chunkMaximumStress.assign(cellChunkCount, 0.0);
    chunkMaximumStrainRate.assign(cellChunkCount, 0.0);
    chunkNewlyFractured.assign(edgeChunkCount, 0U);
    chunkActiveDamaged.assign(edgeChunkCount, 0U);
    chunkMaximumDamage.assign(edgeChunkCount, 0.0);

    // Refresh coupled plate velocity & isostasy whenever a coarse step would advect crust across > 0.40 cell widths
    // (preserves the linearized Kaus free-surface monotonicity bound with bounded <= 2 Myr stabilization duration;
    // zero overhead on normal <= 2 Myr/step runs while preventing frozen-velocity cliff inversion on 5-15 Myr steps).
    constexpr double maximumVelocityRefreshFluxDisplacement = 0.40;
    const std::uint32_t minimumStabilizedSubcycles =
        static_cast<std::uint32_t>(std::max(1.0, std::ceil(durationSeconds / maximumKausStabilizationDurationSeconds)));
    const std::uint32_t maximumCoupledTectonicSubcycles = std::max(16U, minimumStabilizedSubcycles * 4U);

    double remainingDurationSeconds = durationSeconds;
    double currentBeginSeconds = interval.beginSeconds.toDouble();
    for (std::uint32_t subcycle = 0U; subcycle < maximumCoupledTectonicSubcycles && remainingDurationSeconds > 0.0;
         ++subcycle) {
        // 1. Evaluate Archimedes negative-buoyancy slab pull & channel hinge viscous drag on mature oceanic trenches
        //    (deferring trench flexural slabPullForce*/Direction* writes until Picard & transport complete cleanly).
        double subcycleMaximumSlabLoad = 0.0;
        detail::evaluateSlabPullForces(columns, slabPullForcesNewtons, subcycleMaximumSlabLoad, workQueue, {},
                                       &slabDragStiffnessNewtonsSecondsPerMeter, true, {}, &columns, false);
        summary.maximumSlabPullLoadKilogramsPerSquareMeter =
            std::max(summary.maximumSlabPullLoadKilogramsPerSquareMeter, subcycleMaximumSlabLoad);

        // 2. Solve unified visco-plastic Picard thin-viscous-sheet plate velocities in the exact No-Net-Rotation frame
        //    using a bounded subcycle stabilization horizon <= 2 Myr (never inflating Kaus viscosity with 5-15 Myr
        //    steps, while capping subcycleDurationSeconds <= stabilizationStepSeconds on every subcycle so theta >= 1
        //    L-stability always holds without period-2 gravity-current ringing).
        const double stabilizationStepSeconds =
            std::min(remainingDurationSeconds, maximumKausStabilizationDurationSeconds);
        solveThinViscousSheetPlateVelocityInto(columns, slabPullForcesNewtons, velocityOutput, stabilizationStepSeconds,
                                               workQueue, true, slabDragStiffnessNewtonsSecondsPerMeter);
        summary.velocitySolverIterations += velocityOutput.solverIterations;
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

                    // Keep basal traction strictly consistent with resolved (v_mantle - v_plate).
                    const double asthenosphereViscosity = columnMantle::computeAsthenosphereViscosityPascalSeconds(
                        columns.mantleTemperatureKelvin[cellIndex]);
                    const double tractionFactor =
                        asthenosphereViscosity / columnMantle::asthenosphereChannelThicknessMeters;
                    columns.basalTractionEastPascals[cellIndex] =
                        tractionFactor * (columns.mantleVelocityEastMetersPerSecond[cellIndex] - velocityEast);
                    columns.basalTractionNorthPascals[cellIndex] =
                        tractionFactor * (columns.mantleVelocityNorthMetersPerSecond[cellIndex] - velocityNorth);

                    double peakStress = 0.0;
                    double peakStrainRate = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        peakStress = std::max(peakStress, velocityOutput.edgeEffectiveStressPascals[edgeIndex]);
                        peakStrainRate =
                            std::max(peakStrainRate, velocityOutput.edgeTectonicStrainRatePerSecond[edgeIndex]);
                    }
                    columns.tectonicStressPascals[cellIndex] = peakStress;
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

        const double predictedFluxDisplacement = velocityOutput.maximumCellFluxRatePerSecond * remainingDurationSeconds;
        const std::uint32_t remainingSubcyclesAfterCurrent = (maximumCoupledTectonicSubcycles - 1U) - subcycle;
        double subcycleDurationSeconds = std::min(remainingDurationSeconds, stabilizationStepSeconds);
        if (remainingSubcyclesAfterCurrent > 0U && predictedFluxDisplacement > maximumVelocityRefreshFluxDisplacement) {
            const double fluxLimitedDurationSeconds =
                maximumVelocityRefreshFluxDisplacement / std::max(velocityOutput.maximumCellFluxRatePerSecond, 1.0e-30);
            const double tailStabilizationBudgetSeconds = static_cast<double>(remainingSubcyclesAfterCurrent) *
                                                          (0.999999999999 * maximumKausStabilizationDurationSeconds);
            const double minimumDurationToPreserveTailStabilitySeconds = std::min(
                subcycleDurationSeconds, std::max(0.0, remainingDurationSeconds - tailStabilizationBudgetSeconds));
            subcycleDurationSeconds = std::clamp(
                fluxLimitedDurationSeconds, minimumDurationToPreserveTailStabilitySeconds, subcycleDurationSeconds);
        }
        const double subcycleEndSeconds = currentBeginSeconds + subcycleDurationSeconds;

        // 3. Integrate nonlinear Zener-pinned plastic strain-weakening damage & thermal/cratonic healing ODE
        //    at the subcycle fault configuration BEFORE multi-substep advection.
        updateAdvectedPlateDamage(columns, velocityOutput.edgePlasticStrainRatePerSecond, subcycleDurationSeconds,
                                  workQueue);

        // 4. Strictly conservative CFL-substepped TVD crustal advection (including intact-seafloor ridge rift
        //    retention, 2nd-order TVD brittleDamage & lithosphereFabric transport, McKenzie 1978 divergent
        //    lithospheric thinning & damage dilution), Bird (1991) lower-crustal spreading, ridge basalt emplacement,
        //    and subduction recycling + arc felsic differentiation.
        const double rawSubsteps = std::ceil((velocityOutput.maximumCellFluxRatePerSecond * subcycleDurationSeconds) /
                                             crustalAdvectionCflNumber);
        const std::uint32_t substepCount = static_cast<std::uint32_t>(
            std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumCrustalAdvectionSubsteps)));
        summary.advectionSubsteps += substepCount;
        advectAndDifferentiateCrustalColumns(columns, velocityOutput.edgeNormalVelocityMetersPerSecond,
                                             subcycleDurationSeconds, substepCount, summary, workQueue,
                                             velocityOutput.edgeRiftOpeningFactor, surfaceResurfacingOut);

        // 5. Synchronize edgeDamage purely from advected cell-centered brittleDamage (geometric pair mean avoids
        //    sideways halo broadening while erasing abandoned Eulerian scars as plates drift away).
        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                std::uint32_t localNewCount = 0U;
                std::uint32_t localActiveCount = 0U;
                double localMaximumDamage = 0.0;
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto endpoints = edgeEndpointsPointer[edgeIndex];
                    const double firstDamage = columns.brittleDamage[endpoints.firstCellIndex];
                    const double secondDamage = columns.brittleDamage[endpoints.secondCellIndex];
                    const double product = firstDamage * secondDamage;
                    const double advectedPairDamage =
                        product > 0.0 ? std::clamp(std::sqrt(product), 0.0, columnFracture::maximumDamageValue) : 0.0;
                    columns.edgeDamage[edgeIndex] = advectedPairDamage;
                    if (advectedPairDamage > 0.0) {
                        localMaximumDamage = std::max(localMaximumDamage, advectedPairDamage);
                        if (advectedPairDamage >= 0.10) {
                            ++localActiveCount;
                        }
                        if (columns.edgeFractureTimeSeconds[edgeIndex] < 0.0 && advectedPairDamage >= 0.50) {
                            columns.edgeFractureTimeSeconds[edgeIndex] = subcycleEndSeconds;
                            ++localNewCount;
                        }
                    }
                }
                chunkNewlyFractured[chunkIndex] = localNewCount;
                chunkActiveDamaged[chunkIndex] = localActiveCount;
                chunkMaximumDamage[chunkIndex] = localMaximumDamage;
            });

        summary.activeDamagedEdgeCount = 0U;
        for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
            summary.newlyFracturedEdgeCount += chunkNewlyFractured[chunkIndex];
            summary.activeDamagedEdgeCount += chunkActiveDamaged[chunkIndex];
            summary.maximumEdgeDamage = std::max(summary.maximumEdgeDamage, chunkMaximumDamage[chunkIndex]);
        }

        // Refresh Airy+Pratt elevation for the next coupled subcycle and final flexure handoff.
        planetColumns::computeColumnIsostasy(columns, workQueue);
        remainingDurationSeconds -= subcycleDurationSeconds;
        currentBeginSeconds = subcycleEndSeconds;
    }

    // 6. Refresh trench flexural slab-pull forces/directions from the FINAL post-transport, post-isostasy state
    //    passing converged edgeEffectiveYieldFraction so downstream column flexure receives the true active trench
    //    force rather than a pre-advection or yield-lagged fraction.
    double finalMaximumSlabLoad = 0.0;
    computeSlabPullForces(columns, slabPullForcesNewtons, finalMaximumSlabLoad, workQueue,
                          velocityOutput.edgeYieldFraction);
    summary.maximumSlabPullLoadKilogramsPerSquareMeter =
        std::max(summary.maximumSlabPullLoadKilogramsPerSquareMeter, finalMaximumSlabLoad);

    return summary;
}

} // namespace derivean::simulation::columnTectonics
