#include "column-tectonics/fn/EvolveColumnTectonics.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/SolvePlateVelocity.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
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

    ColumnTectonicsStepSummary summary{};

    // 1. Evaluate Archimedes negative-buoyancy slab pull on mature dense oceanic columns bordering damaged trenches.
    std::vector<core::Vector3Double> slabPullForcesNewtons;
    computeSlabPullForces(columns, slabPullForcesNewtons, summary.maximumSlabPullLoadKilogramsPerSquareMeter);

    // 2. Solve matrix-free thin-viscous-sheet plate velocities over fractured lithosphere.
    const auto velocityOutput = solveThinViscousSheetPlateVelocity(columns, slabPullForcesNewtons, workQueue);
    summary.velocitySolverIterations = velocityOutput.solverIterations;
    summary.maximumPlateSpeedMetersPerSecond = velocityOutput.maximumPlateSpeedMetersPerSecond;
    if (cancellation.stop_requested()) {
        return std::unexpected("Column tectonics evolution cancelled");
    }

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& velocity = velocityOutput.plateVelocity3dMetersPerSecond[cellIndex];
        const double velocityEast = core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
        const double velocityNorth = core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
        columns.plateVelocityEastMetersPerSecond[cellIndex] = velocityEast;
        columns.plateVelocityNorthMetersPerSecond[cellIndex] = velocityNorth;

        // Keep basal traction strictly consistent with resolved (v_mantle - v_plate).
        const double asthenosphereViscosity =
            columnMantle::computeAsthenosphereViscosityPascalSeconds(columns.mantleTemperatureKelvin[cellIndex]);
        const double tractionFactor = asthenosphereViscosity / columnMantle::asthenosphereChannelThicknessMeters;
        columns.basalTractionEastPascals[cellIndex] =
            tractionFactor * (columns.mantleVelocityEastMetersPerSecond[cellIndex] - velocityEast);
        columns.basalTractionNorthPascals[cellIndex] =
            tractionFactor * (columns.mantleVelocityNorthMetersPerSecond[cellIndex] - velocityNorth);
    }

    // 3. Evaluate edge-normal plate velocities, CFL substeps, and active-boundary strain-rate damage maintenance.
    std::vector<double> edgeNormalVelocityMetersPerSecond(edgeCount, 0.0);
    std::vector<double> edgeTectonicStrainRatePerSecond(edgeCount, 0.0);
    double maximumOutflowRatePerSecond = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double velocityFromFirst = core::computeDotProduct(
            velocityOutput.plateVelocity3dMetersPerSecond[edge.firstCellIndex], edge.outwardTangentFromFirst);
        const double velocityFromSecond = core::computeDotProduct(
            velocityOutput.plateVelocity3dMetersPerSecond[edge.secondCellIndex], edge.outwardTangentFromSecond);
        const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
        edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

        const double convergenceSpeed = std::abs(velocityFromFirst + velocityFromSecond);
        const double strainRate = convergenceSpeed / std::max(edge.centerDistanceMeters, 1.0);
        edgeTectonicStrainRatePerSecond[edgeIndex] = strainRate;

        // Smoothly maintain active plate-boundary weakness (Bercovici & Ricard 2012, 2014): actively shearing/rifting
        // faults regenerate damage continuously with strainRate * currentDamage; inactive faults heal naturally.
        const double currentDamage = columns.edgeDamage[edgeIndex];
        if (currentDamage > 0.0 && strainRate > 0.0) {
            const double normalizedRate = strainRate / activeBoundaryDamageReferenceStrainRatePerSecond;
            const double regeneration = 1.0 - std::exp(-(normalizedRate * currentDamage * durationSeconds) /
                                                       activeBoundaryDamageMaintenanceTimescaleSeconds);
            columns.edgeDamage[edgeIndex] =
                std::clamp(currentDamage + (columnFracture::maximumDamageValue - currentDamage) * regeneration, 0.0,
                           columnFracture::maximumDamageValue);
        }

        const double minimumArea =
            std::min(grid.cellAreasSquareMeters[edge.firstCellIndex], grid.cellAreasSquareMeters[edge.secondCellIndex]);
        const double outflowRate = (std::abs(normalVelocity) * edge.edgeLengthMeters) / std::max(minimumArea, 1.0);
        maximumOutflowRatePerSecond = std::max(maximumOutflowRatePerSecond, 6.0 * outflowRate);
    }

    // 4. Strictly conservative CFL-substepped crustal advection, Bird (1991) lower-crustal spreading, ridge basalt
    // emplacement, and subduction basalt recycling + arc felsic differentiation.
    const double rawSubsteps = std::ceil((maximumOutflowRatePerSecond * durationSeconds) / crustalAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumCrustalAdvectionSubsteps)));
    summary.advectionSubsteps = substepCount;
    advectAndDifferentiateCrustalColumns(columns, edgeNormalVelocityMetersPerSecond, durationSeconds, substepCount,
                                         summary);

    // 5. Refresh column brittleDamage & strainRatePerSecond so live plate-boundary deformation is visible on maps.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        double peakDamage = columns.brittleDamage[cellIndex];
        double peakStrainRate = columns.strainRatePerSecond[cellIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            peakDamage = std::max(peakDamage, columns.edgeDamage[edgeIndex]);
            peakStrainRate = std::max(peakStrainRate, edgeTectonicStrainRatePerSecond[edgeIndex]);
        }
        columns.brittleDamage[cellIndex] = peakDamage;
        columns.strainRatePerSecond[cellIndex] = peakStrainRate;
    }

    return summary;
}

} // namespace derivean::simulation::columnTectonics
