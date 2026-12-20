#include "column-tectonics/fn/EvolveColumnTectonics.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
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
    const std::size_t edgeCount = columns.edgeCount();
    const double endSeconds = interval.beginSeconds.toDouble() + durationSeconds;

    ColumnTectonicsStepSummary summary{};

    // 1. Evaluate Archimedes negative-buoyancy slab pull & descending-slab Stokes drag on mature oceanic trenches.
    std::vector<core::Vector3Double> slabPullForcesNewtons;
    std::vector<double> slabDragStiffnessNewtonsSecondsPerMeter;
    computeSlabPullForces(columns, slabPullForcesNewtons, summary.maximumSlabPullLoadKilogramsPerSquareMeter, workQueue,
                          {}, &slabDragStiffnessNewtonsSecondsPerMeter);

    // 2. Solve unified visco-plastic Picard thin-viscous-sheet plate velocities in the exact No-Net-Rotation frame.
    const auto velocityOutput = solveThinViscousSheetPlateVelocity(
        columns, slabPullForcesNewtons, durationSeconds, workQueue, &columns, slabDragStiffnessNewtonsSecondsPerMeter);
    summary.velocitySolverIterations = velocityOutput.solverIterations;
    summary.maximumPlateSpeedMetersPerSecond = velocityOutput.maximumPlateSpeedMetersPerSecond;
    if (cancellation.stop_requested()) {
        return std::unexpected("Column tectonics evolution cancelled");
    }

    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    std::vector<double> chunkMaximumStress(cellChunkCount, 0.0);
    std::vector<double> chunkMaximumStrainRate(cellChunkCount, 0.0);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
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

    // Refresh trench flexural slab-pull diagnostics against the converged plate velocity & active yield zones.
    computeSlabPullForces(columns, slabPullForcesNewtons, summary.maximumSlabPullLoadKilogramsPerSquareMeter, workQueue,
                          velocityOutput.edgeYieldFraction);

    // 3. Integrate strictly dt-invariant cell-centered plastic strain-weakening damage & thermal/cratonic healing ODE.
    updateAdvectedPlateDamage(columns, velocityOutput.edgePlasticStrainRatePerSecond, durationSeconds, workQueue);

    // 4. Strictly conservative CFL-substepped TVD crustal advection (including monotone brittleDamage transport &
    //    McKenzie 1978 divergent lithospheric thinning), Bird (1991) lower-crustal spreading, ridge basalt emplacement,
    //    and subduction recycling + arc felsic differentiation.
    const double rawSubsteps =
        std::ceil((velocityOutput.maximumCellFluxRatePerSecond * durationSeconds) / crustalAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumCrustalAdvectionSubsteps)));
    summary.advectionSubsteps = substepCount;
    advectAndDifferentiateCrustalColumns(columns, velocityOutput.edgeNormalVelocityMetersPerSecond, durationSeconds,
                                         substepCount, summary, workQueue, velocityOutput.edgeRiftOpeningFactor);

    // 5. Synchronize edgeDamage purely from advected cell-centered brittleDamage (geometric pair mean avoids sideways
    //    halo broadening while erasing abandoned Eulerian scars as plates drift away).
    const std::size_t edgeChunkCount =
        planetColumns::computeDeterministicChunkCount(edgeCount, planetColumns::deterministicEdgeChunkSize);
    std::vector<std::uint32_t> chunkNewlyFractured(edgeChunkCount, 0U);
    std::vector<std::uint32_t> chunkActiveDamaged(edgeChunkCount, 0U);
    std::vector<double> chunkMaximumDamage(edgeChunkCount, 0.0);

    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            std::uint32_t localNewCount = 0U;
            std::uint32_t localActiveCount = 0U;
            double localMaximumDamage = 0.0;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const double advectedPairDamage =
                    std::clamp(std::sqrt(std::max(0.0, columns.brittleDamage[edge.firstCellIndex] *
                                                           columns.brittleDamage[edge.secondCellIndex])),
                               0.0, columnFracture::maximumDamageValue);
                columns.edgeDamage[edgeIndex] = advectedPairDamage;
                localMaximumDamage = std::max(localMaximumDamage, advectedPairDamage);
                if (advectedPairDamage >= 0.10) {
                    ++localActiveCount;
                }
                if (columns.edgeFractureTimeSeconds[edgeIndex] < 0.0 && advectedPairDamage >= 0.50) {
                    columns.edgeFractureTimeSeconds[edgeIndex] = endSeconds;
                    ++localNewCount;
                }
            }
            chunkNewlyFractured[chunkIndex] = localNewCount;
            chunkActiveDamaged[chunkIndex] = localActiveCount;
            chunkMaximumDamage[chunkIndex] = localMaximumDamage;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
        summary.newlyFracturedEdgeCount += chunkNewlyFractured[chunkIndex];
        summary.activeDamagedEdgeCount += chunkActiveDamaged[chunkIndex];
        summary.maximumEdgeDamage = std::max(summary.maximumEdgeDamage, chunkMaximumDamage[chunkIndex]);
    }

    return summary;
}

} // namespace derivean::simulation::columnTectonics
