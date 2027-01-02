#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/schema/LateralClimateSurfaceScan.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

struct HumidityRadiativeContrastState {
    bool active = false;
    double radiativeCouplingWeight = 0.0;
    std::vector<double> centeredHumidityAnomaly;
};

struct MoistureMeanChunkTotals {
    double areaSquareMeters = 0.0;
    double weightedMoisture = 0.0;
    std::uint32_t positiveCellCount = 0U;
};

// Computes deterministic area-weighted mean committed column precipitable water [kg/m^2] from PlanetColumns warm-start
// storage (bitwise 1T == NT). Returns 0.0 when unavailable, zeroed, or in uniformInsolationControl.
[[nodiscard]] inline double computeAreaWeightedMeanCommittedPrecipitableWater(
    const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U || columns.parameters.uniformInsolationControl) {
        return 0.0;
    }
    const std::size_t cellCount = columns.columnCount();
    if (columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.size() != cellCount) {
        return 0.0;
    }
    const auto& grid = *columns.grid;
    const float* warmStartData = columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.data();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<MoistureMeanChunkTotals> chunkTotalsBuffer(chunkCount);
    MoistureMeanChunkTotals* chunkTotals = chunkTotalsBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localAreaSum{};
            world::CompensatedSum localWeightedMoistureSum{};
            std::uint32_t localPositiveCount = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const float rawValue = warmStartData[index];
                const double localMoisture =
                    (std::isfinite(rawValue) && rawValue > 0.0F) ? static_cast<double>(rawValue) : 0.0;
                if (localMoisture > 0.0) {
                    ++localPositiveCount;
                }
                world::accumulate(localAreaSum, area);
                world::accumulate(localWeightedMoistureSum, area * localMoisture);
            }
            chunkTotals[chunkIndex] = MoistureMeanChunkTotals{
                .areaSquareMeters = world::combined(localAreaSum),
                .weightedMoisture = world::combined(localWeightedMoistureSum),
                .positiveCellCount = localPositiveCount,
            };
        });

    world::CompensatedSum totalAreaSum{};
    world::CompensatedSum totalMoistureSum{};
    std::uint32_t totalPositiveCount = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalAreaSum, chunkTotals[chunkIndex].areaSquareMeters);
        world::accumulate(totalMoistureSum, chunkTotals[chunkIndex].weightedMoisture);
        totalPositiveCount += chunkTotals[chunkIndex].positiveCellCount;
    }
    const double totalArea = world::combined(totalAreaSum);
    const double totalMoisture = world::combined(totalMoistureSum);
    if (totalPositiveCount == 0U || !(totalArea > 0.0) || !(totalMoisture > 0.0) || !std::isfinite(totalMoisture)) {
        return 0.0;
    }
    return totalMoisture / totalArea;
}

// Prepares an exact area-weighted zero-mean bounded humidity anomaly field in [-1, +1] from committed 2D advective
// precipitable water for local cloud shortwave albedo and water-vapor infrared blanketing contrasts (Pierrehumbert
// 2010 Ch. 4; bitwise 1T == NT).
inline void prepareHumidityRadiativeContrastState(const planetColumns::PlanetColumns& columns,
                                                  const LateralClimateSurfaceScan& surfaceScan, bool atmosphereActive,
                                                  HumidityRadiativeContrastState& stateOut,
                                                  core::WorkQueue* workQueue) {
    stateOut.active = false;
    stateOut.radiativeCouplingWeight = 0.0;
    if (!atmosphereActive || !columns.grid || columns.columnCount() == 0U ||
        columns.parameters.uniformInsolationControl || !(columns.atmosphere.surfacePressurePascals > 0.0) ||
        !(surfaceScan.surfaceLiquidWaterAreaFraction > 0.0)) {
        return;
    }
    const double pressureActivation = math::evaluateSmoothStep(0.0, lapseRatePressureActivationUpperPascals,
                                                               columns.atmosphere.surfacePressurePascals);
    const double wetPlanetScale = math::evaluateSmoothStep(0.0, oceanWetnessLapseBlendUpperAreaFraction,
                                                           surfaceScan.surfaceLiquidWaterAreaFraction);
    const double couplingWeight = pressureActivation * wetPlanetScale;
    if (!(couplingWeight > 0.0)) {
        return;
    }
    const double meanPrecipitableWater = surfaceScan.hasMeanCommittedPrecipitableWater
                                             ? surfaceScan.meanCommittedPrecipitableWaterKilogramsPerSquareMeter
                                             : computeAreaWeightedMeanCommittedPrecipitableWater(columns, workQueue);
    if (!(meanPrecipitableWater > 0.0)) {
        return;
    }

    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const float* warmStartData = columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.data();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    stateOut.centeredHumidityAnomaly.assign(cellCount, 0.0);

    planetColumns::DeterministicChunkBuffer<double> chunkAreaTotals(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightedAnomalyTotals(chunkCount, 0.0);
    double* areaTotalPointer = chunkAreaTotals.data();
    double* weightedAnomalyPointer = chunkWeightedAnomalyTotals.data();
    const double moistureFloor = humidityAnomalyRelativeFloorFraction * meanPrecipitableWater;
    const double moistureDenominator = (1.0 + humidityAnomalyRelativeFloorFraction) * meanPrecipitableWater;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localAreaSum{};
            world::CompensatedSum localAnomalySum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const float rawValue = warmStartData[index];
                const double localMoisture =
                    (std::isfinite(rawValue) && rawValue > 0.0F) ? static_cast<double>(rawValue) : 0.0;
                const double rawAnomaly = std::tanh(std::log((localMoisture + moistureFloor) / moistureDenominator));
                stateOut.centeredHumidityAnomaly[index] = rawAnomaly;
                world::accumulate(localAreaSum, area);
                world::accumulate(localAnomalySum, area * rawAnomaly);
            }
            areaTotalPointer[chunkIndex] = world::combined(localAreaSum);
            weightedAnomalyPointer[chunkIndex] = world::combined(localAnomalySum);
        });

    const double totalArea = planetColumns::sumDeterministicChunkTotals(chunkAreaTotals.span());
    if (!(totalArea > 0.0)) {
        return;
    }
    const double meanRawAnomaly =
        planetColumns::sumDeterministicChunkTotals(chunkWeightedAnomalyTotals.span()) / totalArea;

    planetColumns::DeterministicChunkBuffer<double> chunkMaximumMagnitude(chunkCount, 0.0);
    double* maximumMagnitudePointer = chunkMaximumMagnitude.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximum = 0.0;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double centered = stateOut.centeredHumidityAnomaly[index] - meanRawAnomaly;
                stateOut.centeredHumidityAnomaly[index] = centered;
                localMaximum = std::max(localMaximum, std::abs(centered));
            }
            maximumMagnitudePointer[chunkIndex] = localMaximum;
        });

    double globalMaximumMagnitude = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        globalMaximumMagnitude = std::max(globalMaximumMagnitude, maximumMagnitudePointer[chunkIndex]);
    }
    if (globalMaximumMagnitude > 1.0) {
        const double inverseMaximum = 1.0 / globalMaximumMagnitude;
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    stateOut.centeredHumidityAnomaly[index] *= inverseMaximum;
                }
            });
    }
    stateOut.radiativeCouplingWeight = couplingWeight;
    stateOut.active = true;
}

// Removes the exact deterministic area-weighted global mean from a per-cell shortwave flux anomaly vector so
// sum_i A_i * anomaly_i == 0 to machine precision (< 1e-15) with zero net global absorbed-flux shift.
inline void removeAreaWeightedMeanFluxAnomaly(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::vector<double>& fluxAnomalyInOut, core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || fluxAnomalyInOut.size() != cellCount) {
        return;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkAreaTotals(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkFluxTotals(chunkCount, 0.0);
    double* areaPointer = chunkAreaTotals.data();
    double* fluxPointer = chunkFluxTotals.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localArea{};
            world::CompensatedSum localFlux{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                world::accumulate(localArea, area);
                world::accumulate(localFlux, area * fluxAnomalyInOut[index]);
            }
            areaPointer[chunkIndex] = world::combined(localArea);
            fluxPointer[chunkIndex] = world::combined(localFlux);
        });

    const double totalArea = planetColumns::sumDeterministicChunkTotals(chunkAreaTotals.span());
    if (!(totalArea > 0.0)) {
        return;
    }
    const double meanFlux = planetColumns::sumDeterministicChunkTotals(chunkFluxTotals.span()) / totalArea;
    planetColumns::dispatchDeterministicChunks(cellCount, chunkSize, workQueue,
                                               [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                                   for (std::size_t index = beginIndex; index < endIndex; ++index) {
                                                       fluxAnomalyInOut[index] -= meanFlux;
                                                   }
                                               });
}

} // namespace derivean::simulation::columnClimate::detail
