#include "column-mantle/fn/EvolveColumnMantle.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/ScreenedHelmholtzSolver.hpp"
#include "column-mantle/fn/TransportMantleEnergy.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnMantle {

std::expected<ColumnMantleStepSummary, std::string> evolveColumnMantle(planetColumns::PlanetColumns& columns,
                                                                       const time::PhysicalInterval& interval,
                                                                       std::stop_token cancellation,
                                                                       core::WorkQueue* /*workQueue*/) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column mantle evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column mantle evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column mantle evolution cancelled");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 1. Compute solid-angle-weighted mean mantle temperature and zero-mean thermal buoyancy anomaly.
    world::CompensatedSum weightedTemperatureSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        world::accumulate(weightedTemperatureSum, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double totalSolidAngle = std::max(world::combined(solidAngleSum), 1.0e-12);
    const double meanMantleTemperature = world::combined(weightedTemperatureSum) / totalSolidAngle;

    std::vector<double> temperatureAnomalyKelvin(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        temperatureAnomalyKelvin[cellIndex] = columns.mantleTemperatureKelvin[cellIndex] - meanMantleTemperature;
    }

    // 2. Solve screened Helmholtz buoyancy potential Phi_m at whole-mantle convection wavelength l_conv =
    // 0.45*D_mantle.
    const double mantleDepthMeters =
        std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double convectionDepthMeters = std::min(referenceUpperMantleConvectionDepthMeters,
                                                  maximumMantleDepthFractionForUpperChannel * mantleDepthMeters);
    const double smoothingLengthMeters = wholeMantleSmoothingDepthRatio * mantleDepthMeters;

    ColumnMantleStepSummary summary{};
    std::vector<double> smoothedPotentialKelvin;
    summary.helmholtzIterations =
        solveScreenedHelmholtzScalar(grid, smoothingLengthMeters, temperatureAnomalyKelvin, smoothedPotentialKelvin);
    if (cancellation.stop_requested()) {
        return std::unexpected("Column mantle evolution cancelled");
    }

    // 3. Evaluate closed-cell overturning poloidal mantle velocity v_m = -C_vel * grad_s(Phi_m) and basal traction.
    const double meanViscosityPascalSeconds = computeUpperMantleViscosityPascalSeconds(meanMantleTemperature);
    const double stokesVelocityFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
                                         columns.parameters.surfaceGravityMetersPerSecondSquared *
                                         planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                                         convectionDepthMeters * convectionDepthMeters * convectionDepthMeters) /
                                        (stokesChannelFlowGeometricFactor * meanViscosityPascalSeconds);

    std::vector<core::Vector3Double> mantleVelocity3d(cellCount, core::Vector3Double{});
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double potentialSelf = smoothedPotentialKelvin[cellIndex];
        core::Vector3Double gradient{};
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const bool isFirst = (edge.firstCellIndex == cellIndex);
            const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const double midpointAnomaly = 0.5 * (smoothedPotentialKelvin[neighborIndex] - potentialSelf);
            gradient = core::addVectors(gradient, core::scaleVector(tangent, midpointAnomaly * edge.edgeLengthMeters));
        }
        gradient = core::scaleVector(gradient, 1.0 / area);
        const auto& normal = grid.cellDirections[cellIndex];
        gradient =
            core::subtractVectors(gradient, core::scaleVector(normal, core::computeDotProduct(gradient, normal)));

        // Hot plumes (higher Phi_m) diverge outward down the gradient (-grad Phi_m).
        const core::Vector3Double velocity = core::scaleVector(gradient, -stokesVelocityFactor);
        mantleVelocity3d[cellIndex] = velocity;

        const double velocityEast = core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
        const double velocityNorth = core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
        columns.mantleVelocityEastMetersPerSecond[cellIndex] = velocityEast;
        columns.mantleVelocityNorthMetersPerSecond[cellIndex] = velocityNorth;
        summary.maximumMantleVelocityMetersPerSecond =
            std::max(summary.maximumMantleVelocityMetersPerSecond, std::hypot(velocityEast, velocityNorth));

        const double localAsthenosphereViscosity =
            computeAsthenosphereViscosityPascalSeconds(columns.mantleTemperatureKelvin[cellIndex]);
        const double tractionFactor = localAsthenosphereViscosity / asthenosphereChannelThicknessMeters;
        const double tractionEast =
            tractionFactor * (velocityEast - columns.plateVelocityEastMetersPerSecond[cellIndex]);
        const double tractionNorth =
            tractionFactor * (velocityNorth - columns.plateVelocityNorthMetersPerSecond[cellIndex]);
        columns.basalTractionEastPascals[cellIndex] = tractionEast;
        columns.basalTractionNorthPascals[cellIndex] = tractionNorth;
        summary.maximumBasalTractionPascals =
            std::max(summary.maximumBasalTractionPascals, std::hypot(tractionEast, tractionNorth));
    }

    // 4. Strictly zero-sum lateral mantle advection, implicit eddy diffusion, CMB overturning, and Wilson cycle.
    transportMantleThermalEnergy(columns, mantleVelocity3d, meanMantleTemperature, mantleDepthMeters,
                                 convectionDepthMeters, stokesVelocityFactor, durationSeconds, summary);

    // 5. Refresh poloidal mantle velocity from post-transport T_m so column-tectonics pairs matching T_m and v_m.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        temperatureAnomalyKelvin[cellIndex] = columns.mantleTemperatureKelvin[cellIndex] - meanMantleTemperature;
    }
    static_cast<void>(
        solveScreenedHelmholtzScalar(grid, smoothingLengthMeters, temperatureAnomalyKelvin, smoothedPotentialKelvin));
    summary.maximumMantleVelocityMetersPerSecond = 0.0;
    summary.maximumBasalTractionPascals = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double potentialSelf = smoothedPotentialKelvin[cellIndex];
        core::Vector3Double gradient{};
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const bool isFirst = (edge.firstCellIndex == cellIndex);
            const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const double midpointAnomaly = 0.5 * (smoothedPotentialKelvin[neighborIndex] - potentialSelf);
            gradient = core::addVectors(gradient, core::scaleVector(tangent, midpointAnomaly * edge.edgeLengthMeters));
        }
        gradient = core::scaleVector(gradient, 1.0 / area);
        const auto& normal = grid.cellDirections[cellIndex];
        gradient =
            core::subtractVectors(gradient, core::scaleVector(normal, core::computeDotProduct(gradient, normal)));
        const core::Vector3Double velocity = core::scaleVector(gradient, -stokesVelocityFactor);
        const double velocityEast = core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
        const double velocityNorth = core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
        columns.mantleVelocityEastMetersPerSecond[cellIndex] = velocityEast;
        columns.mantleVelocityNorthMetersPerSecond[cellIndex] = velocityNorth;
        summary.maximumMantleVelocityMetersPerSecond =
            std::max(summary.maximumMantleVelocityMetersPerSecond, std::hypot(velocityEast, velocityNorth));

        const double localAsthenosphereViscosity =
            computeAsthenosphereViscosityPascalSeconds(columns.mantleTemperatureKelvin[cellIndex]);
        const double tractionFactor = localAsthenosphereViscosity / asthenosphereChannelThicknessMeters;
        const double tractionEast =
            tractionFactor * (velocityEast - columns.plateVelocityEastMetersPerSecond[cellIndex]);
        const double tractionNorth =
            tractionFactor * (velocityNorth - columns.plateVelocityNorthMetersPerSecond[cellIndex]);
        columns.basalTractionEastPascals[cellIndex] = tractionEast;
        columns.basalTractionNorthPascals[cellIndex] = tractionNorth;
        summary.maximumBasalTractionPascals =
            std::max(summary.maximumBasalTractionPascals, std::hypot(tractionEast, tractionNorth));
    }
    return summary;
}

} // namespace derivean::simulation::columnMantle
