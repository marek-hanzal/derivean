#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics::detail {

// Computes the total authoritative planetary liquid water volume [m^3] without mutating waterMassKilograms.
[[nodiscard]] inline double computeAuthoritativeLiquidWaterVolumeCubicMeters(
    const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return 0.0;
    }
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkWaterMass(chunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWaterMass{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double columnWater = columns.waterMassKilograms[cellIndex];
                if (columnWater > 0.0) {
                    world::accumulate(localWaterMass, columnWater);
                }
            }
            chunkWaterMass[chunkIndex] = world::combined(localWaterMass);
        });
    const double totalWaterMassKilograms =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkWaterMass.data(), chunkCount));
    return totalWaterMassKilograms / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
}

// Refreshes columns.elevationMeters during multi-subcycle tectonic stepping using the current subcycle's hydrostatic
// Airy ocean equilibrium against authoritativeWaterVolumeCubicMeters WITHOUT mutating columns.waterMassKilograms:
//   - Removes the stale pre-subcycle water load (rho_w/rho_m * d_stale) from columns.elevationMeters.
//   - Solves sum_i A_i * max(0, z_sea - h_dry,i) / (1 - rho_w/rho_m) = V_water via deterministic bisection.
//   - Writes zero-mean equilibrium water-loaded elevations so newly uplifted mountains shed stale ocean load and newly
//     subsided basins receive consistent water load for subduction polarity and GPE on subsequent subcycles.
inline void refreshSubcycleWaterLoadedElevation(planetColumns::PlanetColumns& columns,
                                                double authoritativeWaterVolumeCubicMeters,
                                                std::vector<double>& dryElevationScratch,
                                                core::WorkQueue* workQueue = nullptr) {
    if (!columns.grid || columns.columnCount() == 0U || !(authoritativeWaterVolumeCubicMeters > 0.0)) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    dryElevationScratch.resize(cellCount);

    constexpr double inverseWaterDensity = 1.0 / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor = planetColumns::referenceWaterDensityKilogramsPerCubicMeter /
                                       planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double inverseFreeboardFactor = 1.0 / (1.0 - waterLoadFactor);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkMinimumDry(chunkCount, 1.0e30);
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumDry(chunkCount, -1.0e30);
    planetColumns::DeterministicChunkBuffer<double> chunkArea(chunkCount, 0.0);

    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMinimum = 1.0e30;
            double localMaximum = -1.0e30;
            world::CompensatedSum localArea{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double inverseArea = hasInverseAreas ? inverseAreas[cellIndex] : (1.0 / cellArea);
                const double staleWaterDepthMeters =
                    std::max(0.0, columns.waterMassKilograms[cellIndex]) * inverseArea * inverseWaterDensity;
                const double dryElevationMeters =
                    columns.elevationMeters[cellIndex] + waterLoadFactor * staleWaterDepthMeters;
                dryElevationScratch[cellIndex] = dryElevationMeters;
                localMinimum = std::min(localMinimum, dryElevationMeters);
                localMaximum = std::max(localMaximum, dryElevationMeters);
                world::accumulate(localArea, cellArea);
            }
            chunkMinimumDry[chunkIndex] = localMinimum;
            chunkMaximumDry[chunkIndex] = localMaximum;
            chunkArea[chunkIndex] = world::combined(localArea);
        });

    double minimumDryElevation = 1.0e30;
    double maximumDryElevation = -1.0e30;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        minimumDryElevation = std::min(minimumDryElevation, chunkMinimumDry[chunkIndex]);
        maximumDryElevation = std::max(maximumDryElevation, chunkMaximumDry[chunkIndex]);
    }
    const double totalSurfaceArea = std::max(
        1.0, planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkArea.data(), chunkCount)));

    double lowSeaLevel = minimumDryElevation;
    double highSeaLevel =
        maximumDryElevation + (1.0 - waterLoadFactor) * (authoritativeWaterVolumeCubicMeters / totalSurfaceArea);
    constexpr std::uint32_t bisectionIterations = 52U;
    for (std::uint32_t iteration = 0U; iteration < bisectionIterations; ++iteration) {
        const double midSeaLevel = 0.5 * (lowSeaLevel + highSeaLevel);
        world::CompensatedSum volumeSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double freeboardGap = midSeaLevel - dryElevationScratch[cellIndex];
            if (freeboardGap > 0.0) {
                world::accumulate(volumeSum,
                                  grid.cellAreasSquareMeters[cellIndex] * (freeboardGap * inverseFreeboardFactor));
            }
        }
        if (world::combined(volumeSum) < authoritativeWaterVolumeCubicMeters) {
            lowSeaLevel = midSeaLevel;
        } else {
            highSeaLevel = midSeaLevel;
        }
    }
    const double equilibriumSeaLevel = 0.5 * (lowSeaLevel + highSeaLevel);

    planetColumns::DeterministicChunkBuffer<double> chunkWeightedElevation(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSolidAngle(chunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightedElevation{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double dryElevationMeters = dryElevationScratch[cellIndex];
                const double equilibriumWaterDepthMeters =
                    std::max(0.0, equilibriumSeaLevel - dryElevationMeters) * inverseFreeboardFactor;
                const double loadedElevationMeters = dryElevationMeters - waterLoadFactor * equilibriumWaterDepthMeters;
                columns.elevationMeters[cellIndex] = loadedElevationMeters;
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localWeightedElevation, solidAngle * loadedElevationMeters);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkWeightedElevation[chunkIndex] = world::combined(localWeightedElevation);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
        });

    const double totalSolidAngle =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkSolidAngle.data(), chunkCount));
    const double meanLoadedElevationMeters =
        totalSolidAngle > 0.0 ? (planetColumns::sumDeterministicChunkTotals(
                                     std::span<const double>(chunkWeightedElevation.data(), chunkCount)) /
                                 totalSolidAngle)
                              : 0.0;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                columns.elevationMeters[cellIndex] -= meanLoadedElevationMeters;
            }
        });
}

} // namespace derivean::simulation::columnTectonics::detail
