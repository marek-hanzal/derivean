#include "column-tectonics/fn/EvolveColumnTectonics.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/ScreenedHelmholtzSolver.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/SolvePlateVelocity.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

std::expected<ColumnTectonicsStepSummary, std::string> evolveColumnTectonics(planetColumns::PlanetColumns& columns,
                                                                             const time::PhysicalInterval& interval,
                                                                             std::stop_token cancellation,
                                                                             core::WorkQueue* workQueue) {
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

    ColumnTectonicsStepSummary summary{};

    // 1. Evaluate Archimedes negative-buoyancy slab pull on mature dense oceanic columns bordering damaged trenches.
    std::vector<core::Vector3Double> slabPullForcesNewtons;
    computeSlabPullForces(columns, slabPullForcesNewtons, summary.maximumSlabPullLoadKilogramsPerSquareMeter,
                          workQueue);

    // 2. Solve matrix-free thin-viscous-sheet plate velocities in the exact No-Net-Rotation frame.
    const auto velocityOutput =
        solveThinViscousSheetPlateVelocity(columns, slabPullForcesNewtons, durationSeconds, workQueue);
    summary.velocitySolverIterations = velocityOutput.solverIterations;
    summary.maximumPlateSpeedMetersPerSecond = velocityOutput.maximumPlateSpeedMetersPerSecond;
    if (cancellation.stop_requested()) {
        return std::unexpected("Column tectonics evolution cancelled");
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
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
            }
        });

    // 3. Evaluate edge kinematics, exact per-cell CFL outflow rates, and plate-boundary damage evolution.
    const auto kinematicsAndDamage = updatePlateBoundaryKinematicsAndDamage(
        columns, velocityOutput.plateVelocity3dMetersPerSecond, durationSeconds, workQueue);

    // 4. Strictly conservative CFL-substepped TVD crustal advection, Bird (1991) lower-crustal spreading, ridge basalt
    // emplacement, and subduction recycling + arc felsic differentiation.
    const double rawSubsteps =
        std::ceil((kinematicsAndDamage.maximumCellFluxRatePerSecond * durationSeconds) / crustalAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumCrustalAdvectionSubsteps)));
    summary.advectionSubsteps = substepCount;
    advectAndDifferentiateCrustalColumns(columns, kinematicsAndDamage.edgeNormalVelocityMetersPerSecond,
                                         durationSeconds, substepCount, summary, workQueue,
                                         kinematicsAndDamage.edgeRiftOpeningFactor);

    // 5. Refresh column brittleDamage via AT1 phase-field smoothing (l_0 = 90 km) so flexure and damage visuals share
    // a single physical ~180 km boundary-width transition without 1-pixel knife-edge cliffs, plus peak strain rate.
    std::vector<double> rawColumnDamage(cellCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double peakDamage = 0.0;
                double peakStrainRate = columns.strainRatePerSecond[cellIndex];
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    peakDamage = std::max(peakDamage, columns.edgeDamage[edgeIndex]);
                    peakStrainRate =
                        std::max(peakStrainRate, kinematicsAndDamage.edgeTectonicStrainRatePerSecond[edgeIndex]);
                }
                rawColumnDamage[cellIndex] = peakDamage;
                columns.strainRatePerSecond[cellIndex] = peakStrainRate;
            }
        });
    std::vector<double> phaseFieldDamage;
    static_cast<void>(columnMantle::solveScreenedHelmholtzScalar(grid, plateBoundaryPhaseFieldWidthMeters,
                                                                 rawColumnDamage, phaseFieldDamage, false, workQueue));
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                // Blend direct fault peak with AT1 phase-field halo so active trenches keep full broken-plate hinging
                // while flanks transition smoothly across 1-2 L6 cells instead of a 1-pixel guillotine step.
                columns.brittleDamage[cellIndex] =
                    std::clamp(std::max(0.75 * rawColumnDamage[cellIndex] + 0.25 * phaseFieldDamage[cellIndex],
                                        0.65 * phaseFieldDamage[cellIndex]),
                               0.0, 0.999);
            }
        });

    return summary;
}

} // namespace derivean::simulation::columnTectonics
