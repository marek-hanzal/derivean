#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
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
    std::vector<double> seaLevelReducedTemperatureKelvin;
    double meanSeaLevelReducedTemperatureKelvin = 288.0;
    double minimumTemperatureKelvin = std::numeric_limits<double>::infinity();
    double maximumTemperatureKelvin = -std::numeric_limits<double>::infinity();
};

// Scans open-water exposure, air-surface boundary elevation (elevation + liquid water depth), and sea-level-reduced
// potential temperature theta_i = T_s[i] + deltaT_lapse[i] so high mountain elevations do not induce spurious
// sea-level cold-high radial wind divergence (Holton & Hakim 2013 Ch. 2; Gill 1980).
[[nodiscard]] inline SurfaceWindGeometryScan scanSurfaceWindColumnGeometry(const planetColumns::PlanetColumns& columns,
                                                                           double meanSurfaceTemperatureKelvin,
                                                                           core::WorkQueue* workQueue) {
    SurfaceWindGeometryScan scan{};
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

    scan.openWaterMask.assign(cellCount, 0U);
    scan.surfaceBoundaryHeightMeters.assign(cellCount, 0.0);
    scan.seaLevelReducedTemperatureKelvin.assign(cellCount, 0.0);
    std::vector<double> waterDepthMetersByCell(cellCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkTotalArea(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkWetArea(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkWetSurfaceElevationSum(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkAllElevationSum(chunkCount, 0.0);
    double* totalAreaPointer = chunkTotalArea.data();
    double* wetAreaPointer = chunkWetArea.data();
    double* wetSurfaceElevationPointer = chunkWetSurfaceElevationSum.data();
    double* allElevationPointer = chunkAllElevationSum.data();

    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localTotalArea = 0.0;
            double localWetArea = 0.0;
            double localWetSurfaceElevation = 0.0;
            double localAllElevation = 0.0;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const double waterDepthMeters = (area > 0.0 && columns.waterMassKilograms[index] > 0.0)
                                                    ? (columns.waterMassKilograms[index] / (area * waterDensity))
                                                    : 0.0;
                waterDepthMetersByCell[index] = waterDepthMeters;
                const double seaIceCover = index < columns.surfaceIceFraction.size()
                                               ? std::clamp(columns.surfaceIceFraction[index], 0.0, 1.0)
                                               : 0.0;
                scan.openWaterMask[index] = (waterDepthMeters > columnHydrosphere::minimumOceanWaveWaterDepthMeters &&
                                             seaIceCover < columnHydrosphere::packIceWindFetchBlockingFraction)
                                                ? 1U
                                                : 0U;
                const double boundaryHeight = columns.elevationMeters[index] + waterDepthMeters;
                scan.surfaceBoundaryHeightMeters[index] = boundaryHeight;
                localTotalArea += area;
                localAllElevation += area * columns.elevationMeters[index];
                if (waterDepthMeters > 0.0) {
                    localWetArea += area;
                    localWetSurfaceElevation += area * boundaryHeight;
                }
            }
            totalAreaPointer[chunkIndex] = localTotalArea;
            wetAreaPointer[chunkIndex] = localWetArea;
            wetSurfaceElevationPointer[chunkIndex] = localWetSurfaceElevation;
            allElevationPointer[chunkIndex] = localAllElevation;
        });

    double totalArea = 0.0;
    double wetArea = 0.0;
    double wetSurfaceElevation = 0.0;
    double allElevation = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        totalArea += totalAreaPointer[chunkIndex];
        wetArea += wetAreaPointer[chunkIndex];
        wetSurfaceElevation += wetSurfaceElevationPointer[chunkIndex];
        allElevation += allElevationPointer[chunkIndex];
    }
    const double wetAreaFraction = totalArea > 0.0 ? std::clamp(wetArea / totalArea, 0.0, 1.0) : 0.0;
    const double seaLevelReferenceMeters =
        wetArea > 0.0 ? (wetSurfaceElevation / wetArea) : (totalArea > 0.0 ? (allElevation / totalArea) : 0.0);
    const double specificHeat = computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(columns.atmosphere);
    const double lapseRateKelvinPerMeter = evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(
        columns.parameters.surfaceGravityMetersPerSecondSquared, specificHeat,
        columns.atmosphere.surfacePressurePascals, wetAreaFraction);
    const double baseGreenhouseFactor = std::max(columns.atmosphere.greenhouseBlanketingFactor, 1.0);

    planetColumns::DeterministicChunkBuffer<double> chunkMinimumTemperature(chunkCount,
                                                                            std::numeric_limits<double>::infinity());
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumTemperature(chunkCount,
                                                                            -std::numeric_limits<double>::infinity());
    double* minimumTemperaturePointer = chunkMinimumTemperature.data();
    double* maximumTemperaturePointer = chunkMaximumTemperature.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMinimum = std::numeric_limits<double>::infinity();
            double localMaximum = -std::numeric_limits<double>::infinity();
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double heightAboveSeaLevel =
                    waterDepthMetersByCell[index] > 0.0
                        ? 0.0
                        : std::max(0.0, columns.elevationMeters[index] - seaLevelReferenceMeters);
                const double lapseCooling = evaluateElevationLapseCoolingKelvin(
                    baseGreenhouseFactor, heightAboveSeaLevel, lapseRateKelvinPerMeter, meanSurfaceTemperatureKelvin);
                const double reducedTemperature = columns.surfaceTemperatureKelvin[index] + lapseCooling;
                scan.seaLevelReducedTemperatureKelvin[index] = reducedTemperature;
                localMinimum = std::min(localMinimum, reducedTemperature);
                localMaximum = std::max(localMaximum, reducedTemperature);
            }
            minimumTemperaturePointer[chunkIndex] = localMinimum;
            maximumTemperaturePointer[chunkIndex] = localMaximum;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        scan.minimumTemperatureKelvin = std::min(scan.minimumTemperatureKelvin, minimumTemperaturePointer[chunkIndex]);
        scan.maximumTemperatureKelvin = std::max(scan.maximumTemperatureKelvin, maximumTemperaturePointer[chunkIndex]);
    }
    scan.meanSeaLevelReducedTemperatureKelvin = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, scan.seaLevelReducedTemperatureKelvin, meanSurfaceTemperatureKelvin, workQueue);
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
