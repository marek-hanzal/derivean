#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"
#include "column-climate/fn/TwoDimensionalSurfaceWindHelpers.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

struct SurfaceWindGeometryScan {
    std::vector<std::uint8_t> openWaterMask;
    std::vector<double> surfaceBoundaryHeightMeters;
    double minimumTemperatureKelvin = std::numeric_limits<double>::infinity();
    double maximumTemperatureKelvin = -std::numeric_limits<double>::infinity();
};

// Scans open-water exposure, air-surface boundary elevation (elevation + liquid water depth), and global temperature
// extrema deterministically across WorkQueue chunks.
[[nodiscard]] inline SurfaceWindGeometryScan scanSurfaceWindColumnGeometry(const planetColumns::PlanetColumns& columns,
                                                                           core::WorkQueue* workQueue) {
    SurfaceWindGeometryScan scan{};
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

    scan.openWaterMask.assign(cellCount, 0U);
    scan.surfaceBoundaryHeightMeters.assign(cellCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkMinimumTemperature(chunkCount,
                                                                            std::numeric_limits<double>::infinity());
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumTemperature(chunkCount,
                                                                            -std::numeric_limits<double>::infinity());
    double* minimumTemperaturePointer = chunkMinimumTemperature.data();
    double* maximumTemperaturePointer = chunkMaximumTemperature.data();

    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMinimum = std::numeric_limits<double>::infinity();
            double localMaximum = -std::numeric_limits<double>::infinity();
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const double waterDepthMeters = (area > 0.0 && columns.waterMassKilograms[index] > 0.0)
                                                    ? (columns.waterMassKilograms[index] / (area * waterDensity))
                                                    : 0.0;
                const double seaIceCover = index < columns.surfaceIceFraction.size()
                                               ? std::clamp(columns.surfaceIceFraction[index], 0.0, 1.0)
                                               : 0.0;
                scan.openWaterMask[index] = (waterDepthMeters > columnHydrosphere::minimumOceanWaveWaterDepthMeters &&
                                             seaIceCover < columnHydrosphere::packIceWindFetchBlockingFraction)
                                                ? 1U
                                                : 0U;
                scan.surfaceBoundaryHeightMeters[index] = columns.elevationMeters[index] + waterDepthMeters;
                const double temperature = columns.surfaceTemperatureKelvin[index];
                localMinimum = std::min(localMinimum, temperature);
                localMaximum = std::max(localMaximum, temperature);
            }
            minimumTemperaturePointer[chunkIndex] = localMinimum;
            maximumTemperaturePointer[chunkIndex] = localMaximum;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        scan.minimumTemperatureKelvin = std::min(scan.minimumTemperatureKelvin, minimumTemperaturePointer[chunkIndex]);
        scan.maximumTemperatureKelvin = std::max(scan.maximumTemperatureKelvin, maximumTemperaturePointer[chunkIndex]);
    }
    return scan;
}

// Computes the 1,800 km screened-Helmholtz smoothed regional thermal anomaly T* = (I - L^2 Laplacian)^-1 (T - T_zonal)
// alongside the 19-node zonal mean temperature profile T_zonal(latitude).
// Returns false and leaves smoothedAnomalyOut zeroed when surface temperatures are zonally or globally uniform.
[[nodiscard]] inline bool computeSmoothedRegionalThermalAnomaly(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const VoronoiDualEdgeTopology& dualTopology,
    std::span<const double> surfaceTemperatureKelvin, double meanSurfaceTemperatureKelvin,
    double minimumTemperatureKelvin, double maximumTemperatureKelvin,
    std::array<double, zonalTemperatureLatitudeNodeCount>& zonalProfileOut, std::vector<double>& smoothedAnomalyOut,
    core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    zonalProfileOut.fill(meanSurfaceTemperatureKelvin);
    smoothedAnomalyOut.assign(cellCount, 0.0);
    if ((maximumTemperatureKelvin - minimumTemperatureKelvin) <= thermalAnomalyMinimumSpanKelvin) {
        return false;
    }

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    zonalProfileOut =
        computeZonalMeanTemperatureProfile(grid, surfaceTemperatureKelvin, meanSurfaceTemperatureKelvin, workQueue);

    std::vector<double> rawThermalAnomaly(cellCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumAnomaly(chunkCount, 0.0);
    double* maximumAnomalyPointer = chunkMaximumAnomaly.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumAnomaly = 0.0;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double zonalTemperature =
                    sampleZonalMeanTemperature(zonalProfileOut, grid.cellDirections[index].coordinateY);
                const double anomaly = surfaceTemperatureKelvin[index] - zonalTemperature;
                rawThermalAnomaly[index] = anomaly;
                localMaximumAnomaly = std::max(localMaximumAnomaly, std::abs(anomaly));
            }
            maximumAnomalyPointer[chunkIndex] = localMaximumAnomaly;
        });

    double globalMaximumAnomaly = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        globalMaximumAnomaly = std::max(globalMaximumAnomaly, maximumAnomalyPointer[chunkIndex]);
    }
    if (globalMaximumAnomaly <= thermalAnomalyMinimumSpanKelvin) {
        return false;
    }

    SparseVoronoiLinearSystem helmholtzSystem{};
    assembleScreenedHelmholtzVoronoiSystem(grid, dualTopology, thermalAnomalySmoothingLengthMeters, rawThermalAnomaly,
                                           helmholtzSystem);
    static_cast<void>(
        solveSparseVoronoiLinearSystem(helmholtzSystem, smoothedAnomalyOut, false, workQueue, 1.0e-8, 250U));
    return true;
}

} // namespace derivean::simulation::columnClimate::detail
