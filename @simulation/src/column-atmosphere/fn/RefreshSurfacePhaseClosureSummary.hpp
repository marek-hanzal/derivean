#pragma once

#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

struct PhaseClosureRefreshTotals {
    double basaltMass = 0.0;
    double crustEnergy = 0.0;
    double crustHeatCapacity = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double weightedCrustTemperature = 0.0;
    double weightedLiquidFraction = 0.0;
    double spatialWaterMass = 0.0;
    double spatialIceMass = 0.0;
    double minimumSurfaceTemperatureKelvin = std::numeric_limits<double>::infinity();
};

// Lightweight parallel refresh of strictly the fields mutated during runCoupledSurfacePhaseClosure (temperatures,
// liquid fraction, crust energy/capacity, optional basalt mass, and optional water/ice), avoiding redundant full
// 25-array stratosphere/vegetation/albedo/snow-cover scans on every phase-closure iteration.
inline void refreshSurfacePhaseClosureSummary(const planetColumns::PlanetColumns& columns, bool refreshBasaltMass,
                                              bool refreshWaterAndIce, core::WorkQueue* workQueue,
                                              GlobalColumnSurfaceSummary& workingSurfaceInOut,
                                              double& minimumSurfaceTemperatureOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<PhaseClosureRefreshTotals> chunkBuffer(chunkCount);
    PhaseClosureRefreshTotals* chunkTotals = chunkBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum basaltSum{};
            world::CompensatedSum crustEnergySum{};
            world::CompensatedSum capacitySum{};
            world::CompensatedSum surfaceTemperatureSum{};
            world::CompensatedSum crustTemperatureSum{};
            world::CompensatedSum liquidSum{};
            world::CompensatedSum waterSum{};
            world::CompensatedSum iceSum{};
            double localMinimumSurfaceTemperature = std::numeric_limits<double>::infinity();

            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
                localMinimumSurfaceTemperature = std::min(localMinimumSurfaceTemperature, surfaceTemperature);
                world::accumulate(surfaceTemperatureSum, solidAngle * surfaceTemperature);
                world::accumulate(crustTemperatureSum, solidAngle * columns.crustTemperatureKelvin[columnIndex]);
                const double liquid = columns.surfaceLiquidFraction[columnIndex];
                if (liquid != 0.0) {
                    world::accumulate(liquidSum, solidAngle * liquid);
                }
                world::accumulate(crustEnergySum, columns.crustInternalEnergyJoules[columnIndex]);
                world::accumulate(capacitySum,
                                  computeColumnCrustThermalCapacity(columns, columnIndex).heatCapacityJoulesPerKelvin);
                if (refreshBasaltMass) {
                    world::accumulate(basaltSum, columns.basaltMassKilograms[columnIndex]);
                }
                if (refreshWaterAndIce) {
                    const double water = columns.waterMassKilograms[columnIndex];
                    const double ice = columns.surfaceIceMassKilograms[columnIndex];
                    world::accumulate(waterSum, water > 0.0 ? water : std::max(0.0, ice));
                    world::accumulate(iceSum, ice);
                }
            }
            chunkTotals[chunkIndex] = PhaseClosureRefreshTotals{
                .basaltMass = world::combined(basaltSum),
                .crustEnergy = world::combined(crustEnergySum),
                .crustHeatCapacity = world::combined(capacitySum),
                .weightedSurfaceTemperature = world::combined(surfaceTemperatureSum),
                .weightedCrustTemperature = world::combined(crustTemperatureSum),
                .weightedLiquidFraction = world::combined(liquidSum),
                .spatialWaterMass = world::combined(waterSum),
                .spatialIceMass = world::combined(iceSum),
                .minimumSurfaceTemperatureKelvin = localMinimumSurfaceTemperature,
            };
        });

    world::CompensatedSum basaltSum{};
    world::CompensatedSum crustEnergySum{};
    world::CompensatedSum capacitySum{};
    world::CompensatedSum surfaceTemperatureSum{};
    world::CompensatedSum crustTemperatureSum{};
    world::CompensatedSum liquidSum{};
    world::CompensatedSum waterSum{};
    world::CompensatedSum iceSum{};
    double globalMinimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunk = chunkTotals[chunkIndex];
        world::accumulate(basaltSum, chunk.basaltMass);
        world::accumulate(crustEnergySum, chunk.crustEnergy);
        world::accumulate(capacitySum, chunk.crustHeatCapacity);
        world::accumulate(surfaceTemperatureSum, chunk.weightedSurfaceTemperature);
        world::accumulate(crustTemperatureSum, chunk.weightedCrustTemperature);
        world::accumulate(liquidSum, chunk.weightedLiquidFraction);
        world::accumulate(waterSum, chunk.spatialWaterMass);
        world::accumulate(iceSum, chunk.spatialIceMass);
        globalMinimumSurfaceTemperature =
            std::min(globalMinimumSurfaceTemperature, chunk.minimumSurfaceTemperatureKelvin);
    }

    const double inverseSolidAngle = 1.0 / std::max(workingSurfaceInOut.totalSolidAngle, 1.0e-12);
    workingSurfaceInOut.totalCrustEnergyJoules = world::combined(crustEnergySum);
    workingSurfaceInOut.totalCrustHeatCapacityJoulesPerKelvin = world::combined(capacitySum);
    workingSurfaceInOut.meanSurfaceTemperatureKelvin = world::combined(surfaceTemperatureSum) * inverseSolidAngle;
    workingSurfaceInOut.meanCrustTemperatureKelvin = world::combined(crustTemperatureSum) * inverseSolidAngle;
    workingSurfaceInOut.meanSurfaceLiquidFraction =
        std::clamp(world::combined(liquidSum) * inverseSolidAngle, 0.0, 1.0);
    if (refreshBasaltMass) {
        workingSurfaceInOut.totalBasaltMassKilograms = world::combined(basaltSum);
    }
    if (refreshWaterAndIce) {
        workingSurfaceInOut.totalSpatialSurfaceWaterMassKilograms = world::combined(waterSum);
        workingSurfaceInOut.totalSpatialSurfaceIceMassKilograms = world::combined(iceSum);
    }
    minimumSurfaceTemperatureOut = globalMinimumSurfaceTemperature;
}

} // namespace derivean::simulation::columnAtmosphere::detail
