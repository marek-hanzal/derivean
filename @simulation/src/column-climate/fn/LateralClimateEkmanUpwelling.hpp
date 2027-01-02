#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

struct OceanTemperatureChunkStatistics {
    double areaSquareMeters = 0.0;
    double weightedTemperature = 0.0;
    double minimumTemperatureKelvin = std::numeric_limits<double>::infinity();
    double maximumTemperatureKelvin = -std::numeric_limits<double>::infinity();
};

struct UpwellingBalanceChunkTotals {
    double coolingPowerWatts = 0.0;
    double downwellingVolumeRateCubicMetersPerSecond = 0.0;
};

// Exact zero-sum Ekman vertical heat exchange across active ocean cells:
//   - Upwelling cells (w_Ek > 0, T > T_thermo) cool at rate gamma_upw = 0.25 * rho_w * c_p_w * w_Ek toward T_thermo.
//   - Exact compensating warming is distributed across downwelling cells (w_Ek < 0) proportional to A_j * (-w_Ek[j]),
//     guaranteeing sum_{i in ocean} A_i * F_upw[i] == 0 to < 1e-15 (bitwise 1T == NT).
inline void evaluateZeroSumEkmanUpwellingHeatFlux(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const PlanetaryOceanCirculationField& oceanCirculationField,
    std::span<const double> potentialTemperatureKelvin, std::span<const double> elevationLapseCoolingKelvin,
    bool uniformInsolationControl, std::vector<double>& upwellingHeatFluxOut, std::vector<double>& upwellingDampingOut,
    core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    if (!oceanCirculationField.hasActiveOceanCirculation || uniformInsolationControl ||
        oceanCirculationField.activeOceanMask.size() != cellCount ||
        oceanCirculationField.ekmanUpwellingVelocityMetersPerSecond.size() != cellCount) {
        upwellingHeatFluxOut.assign(cellCount, 0.0);
        upwellingDampingOut.assign(cellCount, 0.0);
        return;
    }
    upwellingHeatFluxOut.resize(cellCount);
    upwellingDampingOut.resize(cellCount);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<OceanTemperatureChunkStatistics> statisticsBuffer(chunkCount);
    OceanTemperatureChunkStatistics* statisticsPointer = statisticsBuffer.data();
    constexpr double cosmicBackground = material::cosmicMicrowaveBackgroundTemperatureKelvin;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum areaSum{};
            world::CompensatedSum weightedTemperatureSum{};
            double localMinimum = std::numeric_limits<double>::infinity();
            double localMaximum = -std::numeric_limits<double>::infinity();
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (oceanCirculationField.activeOceanMask[index] == 0U) {
                    continue;
                }
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const double surfaceTemperature =
                    std::max(cosmicBackground, potentialTemperatureKelvin[index] - elevationLapseCoolingKelvin[index]);
                world::accumulate(areaSum, area);
                world::accumulate(weightedTemperatureSum, area * surfaceTemperature);
                localMinimum = std::min(localMinimum, surfaceTemperature);
                localMaximum = std::max(localMaximum, surfaceTemperature);
            }
            statisticsPointer[chunkIndex] = OceanTemperatureChunkStatistics{
                .areaSquareMeters = world::combined(areaSum),
                .weightedTemperature = world::combined(weightedTemperatureSum),
                .minimumTemperatureKelvin = localMinimum,
                .maximumTemperatureKelvin = localMaximum,
            };
        });

    world::CompensatedSum totalOceanAreaSum{};
    world::CompensatedSum totalWeightedTemperatureSum{};
    double minimumOceanTemperature = std::numeric_limits<double>::infinity();
    double maximumOceanTemperature = -std::numeric_limits<double>::infinity();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalOceanAreaSum, statisticsPointer[chunkIndex].areaSquareMeters);
        world::accumulate(totalWeightedTemperatureSum, statisticsPointer[chunkIndex].weightedTemperature);
        minimumOceanTemperature =
            std::min(minimumOceanTemperature, statisticsPointer[chunkIndex].minimumTemperatureKelvin);
        maximumOceanTemperature =
            std::max(maximumOceanTemperature, statisticsPointer[chunkIndex].maximumTemperatureKelvin);
    }
    const double totalOceanArea = world::combined(totalOceanAreaSum);
    if (!(totalOceanArea > 0.0) || !(maximumOceanTemperature > minimumOceanTemperature)) {
        return;
    }

    const double meanOceanTemperature = world::combined(totalWeightedTemperatureSum) / totalOceanArea;
    const double thermoclineDrop =
        std::min(ekmanThermoclineMaximumTemperatureDropKelvin,
                 ekmanThermoclineSpanTemperatureFraction * (maximumOceanTemperature - minimumOceanTemperature));
    const double thermoclineTemperature =
        std::max(columnHydrosphere::seaIceSeawaterFreezingPointKelvin, meanOceanTemperature - thermoclineDrop);
    constexpr double upwellingPrefactor = ekmanUpwellingThermalCouplingFraction *
                                          referenceSeawaterDensityKilogramsPerCubicMeter *
                                          seawaterSpecificHeatCapacityJoulesPerKilogramKelvin;

    planetColumns::DeterministicChunkBuffer<UpwellingBalanceChunkTotals> balanceBuffer(chunkCount);
    UpwellingBalanceChunkTotals* balancePointer = balanceBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum coolingPowerSum{};
            world::CompensatedSum downwellingVolumeSum{};
            const std::uint8_t* activeMask = oceanCirculationField.activeOceanMask.data();
            const double* cellAreas = grid.cellAreasSquareMeters.data();
            const double* upwellingVelocities = oceanCirculationField.ekmanUpwellingVelocityMetersPerSecond.data();
            const double* potentialTemperatures = potentialTemperatureKelvin.data();
            const double* lapseCoolings = elevationLapseCoolingKelvin.data();
            double* heatFluxOutData = upwellingHeatFluxOut.data();
            double* dampingOutData = upwellingDampingOut.data();
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                double heatFlux = 0.0;
                double damping = 0.0;
                if (activeMask[index] != 0U) {
                    const double area = std::max(cellAreas[index], 0.0);
                    const double upwellingVelocity = upwellingVelocities[index];
                    if (upwellingVelocity > 0.0) {
                        const double surfaceTemperature =
                            std::max(cosmicBackground, potentialTemperatures[index] - lapseCoolings[index]);
                        const double excessTemperature = surfaceTemperature - thermoclineTemperature;
                        if (excessTemperature > 0.0) {
                            damping = upwellingPrefactor * upwellingVelocity;
                            heatFlux = -damping * excessTemperature;
                            world::accumulate(coolingPowerSum, area * (-heatFlux));
                        }
                    } else if (upwellingVelocity < 0.0) {
                        world::accumulate(downwellingVolumeSum, area * (-upwellingVelocity));
                    }
                }
                dampingOutData[index] = damping;
                heatFluxOutData[index] = heatFlux;
            }
            balancePointer[chunkIndex] = UpwellingBalanceChunkTotals{
                .coolingPowerWatts = world::combined(coolingPowerSum),
                .downwellingVolumeRateCubicMetersPerSecond = world::combined(downwellingVolumeSum),
            };
        });

    world::CompensatedSum totalCoolingPowerSum{};
    world::CompensatedSum totalDownwellingVolumeSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalCoolingPowerSum, balancePointer[chunkIndex].coolingPowerWatts);
        world::accumulate(totalDownwellingVolumeSum,
                          balancePointer[chunkIndex].downwellingVolumeRateCubicMetersPerSecond);
    }
    const double totalCoolingPower = world::combined(totalCoolingPowerSum);
    const double totalDownwellingVolume = world::combined(totalDownwellingVolumeSum);
    if (!(totalCoolingPower > 0.0) || !(totalDownwellingVolume > 0.0)) {
        std::fill(upwellingHeatFluxOut.begin(), upwellingHeatFluxOut.end(), 0.0);
        std::fill(upwellingDampingOut.begin(), upwellingDampingOut.end(), 0.0);
        return;
    }

    const double compensatingWarmingPerVelocity = totalCoolingPower / totalDownwellingVolume;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (oceanCirculationField.activeOceanMask[index] == 0U) {
                    continue;
                }
                const double upwellingVelocity = oceanCirculationField.ekmanUpwellingVelocityMetersPerSecond[index];
                if (upwellingVelocity < 0.0) {
                    upwellingHeatFluxOut[index] = compensatingWarmingPerVelocity * (-upwellingVelocity);
                }
            }
        });
}

} // namespace derivean::simulation::columnClimate::detail
