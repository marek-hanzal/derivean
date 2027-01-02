// Cohesive loop-fused regional thermal-anomaly smoother (269 lines): solves the screened Helmholtz elevation lapse
// operator and fuses global solid-angle mean updates directly into Pass 2 without redundant full-planet scans.
#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/OrographicWindDeflectionHelpers.hpp"
#include "column-climate/fn/TwoDimensionalSurfaceWindHelpers.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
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
    std::vector<double> diabaticWindForcingTemperatureKelvin;
    double seaLevelReferenceMeters = 0.0;
    double meanSeaLevelReducedTemperatureKelvin = 288.0;
    double meanDiabaticWindForcingTemperatureKelvin = 288.0;
    double minimumTemperatureKelvin = std::numeric_limits<double>::infinity();
    double maximumTemperatureKelvin = -std::numeric_limits<double>::infinity();
    double minimumDiabaticTemperatureKelvin = std::numeric_limits<double>::infinity();
    double maximumDiabaticTemperatureKelvin = -std::numeric_limits<double>::infinity();
};

struct WindGeometryChunkTotals {
    double totalAreaSquareMeters = 0.0;
    double wetAreaSquareMeters = 0.0;
    double deepOceanSolidAngle = 0.0;
    double deepOceanElevationSum = 0.0;
};

struct WindTemperatureSpanChunk {
    double minimumReducedKelvin = std::numeric_limits<double>::infinity();
    double maximumReducedKelvin = -std::numeric_limits<double>::infinity();
    double minimumDiabaticKelvin = std::numeric_limits<double>::infinity();
    double maximumDiabaticKelvin = -std::numeric_limits<double>::infinity();
    double solidAngleSum = 0.0;
    double weightedReducedTemperatureSum = 0.0;
    double weightedDiabaticTemperatureSum = 0.0;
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
    scan.diabaticWindForcingTemperatureKelvin.assign(cellCount, 0.0);
    scratchMemory::ScopedPooledVector<double> waterDepthScratch(cellCount);
    auto& waterDepthMetersByCell = waterDepthScratch.get();
    waterDepthMetersByCell.assign(cellCount, 0.0);
    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const double boilingThresholdKelvin = atmosphereActive
                                              ? columnHydrosphere::detail::computeEffectiveLocalBoilingThresholdKelvin(
                                                    columns, meanSurfaceTemperatureKelvin)
                                              : 0.0;
    planetColumns::DeterministicChunkBuffer<WindGeometryChunkTotals> chunkTotalsBuffer(chunkCount);
    WindGeometryChunkTotals* chunkTotalsPointer = chunkTotalsBuffer.data();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            WindGeometryChunkTotals localTotals{};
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
                localTotals.totalAreaSquareMeters += area;
                const double temperature = columns.surfaceTemperatureKelvin[index];
                const bool subBoiling = !columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, index) &&
                                        !(boilingThresholdKelvin > 0.0 && temperature > boilingThresholdKelvin);
                if (waterDepthMeters > 0.0 && subBoiling) {
                    localTotals.wetAreaSquareMeters += area;
                    if (waterDepthMeters > minimumActiveOceanDepthMeters) {
                        const double solidAngle = grid.cellSolidAnglesSteradians[index];
                        localTotals.deepOceanSolidAngle += solidAngle;
                        localTotals.deepOceanElevationSum += solidAngle * boundaryHeight;
                    }
                }
            }
            chunkTotalsPointer[chunkIndex] = localTotals;
        });

    WindGeometryChunkTotals globalTotals{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        globalTotals.totalAreaSquareMeters += chunkTotalsPointer[chunkIndex].totalAreaSquareMeters;
        globalTotals.wetAreaSquareMeters += chunkTotalsPointer[chunkIndex].wetAreaSquareMeters;
        globalTotals.deepOceanSolidAngle += chunkTotalsPointer[chunkIndex].deepOceanSolidAngle;
        globalTotals.deepOceanElevationSum += chunkTotalsPointer[chunkIndex].deepOceanElevationSum;
    }
    const double wetAreaFraction =
        globalTotals.totalAreaSquareMeters > 0.0
            ? std::clamp(globalTotals.wetAreaSquareMeters / globalTotals.totalAreaSquareMeters, 0.0, 1.0)
            : 0.0;
    const double seaLevelReferenceMeters = globalTotals.deepOceanSolidAngle > 0.0
                                               ? (globalTotals.deepOceanElevationSum / globalTotals.deepOceanSolidAngle)
                                               : 0.0;
    scan.seaLevelReferenceMeters = seaLevelReferenceMeters;
    const double baseGreenhouseFactor = std::max(columns.atmosphere.greenhouseBlanketingFactor, 1.0);
    const bool applyLapseRestoration =
        atmosphereActive && !columns.parameters.uniformInsolationControl && (baseGreenhouseFactor > 1.0);
    const bool applyBowenLandContrast = atmosphereActive && !columns.parameters.uniformInsolationControl &&
                                        (wetAreaFraction > landBowenContrastMinimumWetAreaFraction);
    const double specificHeat = computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(columns.atmosphere);
    const double lapseRateKelvinPerMeter =
        applyLapseRestoration ? evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(
                                    columns.parameters.surfaceGravityMetersPerSecondSquared, specificHeat,
                                    columns.atmosphere.surfacePressurePascals, wetAreaFraction)
                              : 0.0;

    planetColumns::DeterministicChunkBuffer<WindTemperatureSpanChunk> chunkTemperatureSpans(chunkCount);
    WindTemperatureSpanChunk* spanPointer = chunkTemperatureSpans.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            WindTemperatureSpanChunk localSpan{};
            world::CompensatedSum solidAngleSum{};
            world::CompensatedSum weightedReducedSum{};
            world::CompensatedSum weightedDiabaticSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const bool hasSurfaceWater = waterDepthMetersByCell[index] > 0.0;
                const double heightAboveSeaLevel =
                    hasSurfaceWater ? 0.0 : std::max(0.0, columns.elevationMeters[index] - seaLevelReferenceMeters);
                const double lapseCooling =
                    applyLapseRestoration
                        ? evaluateElevationLapseCoolingKelvin(baseGreenhouseFactor, heightAboveSeaLevel,
                                                              lapseRateKelvinPerMeter, meanSurfaceTemperatureKelvin)
                        : 0.0;
                const double reducedTemperature = columns.surfaceTemperatureKelvin[index] + lapseCooling;
                const double diabaticTemperature =
                    reducedTemperature + (applyBowenLandContrast
                                              ? evaluateColumnBowenDiabaticTemperatureShiftKelvin(
                                                    columns, index, hasSurfaceWater, reducedTemperature,
                                                    boilingThresholdKelvin, wetAreaFraction)
                                              : 0.0);
                scan.seaLevelReducedTemperatureKelvin[index] = reducedTemperature;
                scan.diabaticWindForcingTemperatureKelvin[index] = diabaticTemperature;
                localSpan.minimumReducedKelvin = std::min(localSpan.minimumReducedKelvin, reducedTemperature);
                localSpan.maximumReducedKelvin = std::max(localSpan.maximumReducedKelvin, reducedTemperature);
                localSpan.minimumDiabaticKelvin = std::min(localSpan.minimumDiabaticKelvin, diabaticTemperature);
                localSpan.maximumDiabaticKelvin = std::max(localSpan.maximumDiabaticKelvin, diabaticTemperature);
                const double solidAngle = grid.cellSolidAnglesSteradians[index];
                world::accumulate(solidAngleSum, solidAngle);
                world::accumulate(weightedReducedSum, solidAngle * reducedTemperature);
                world::accumulate(weightedDiabaticSum, solidAngle * diabaticTemperature);
            }
            localSpan.solidAngleSum = world::combined(solidAngleSum);
            localSpan.weightedReducedTemperatureSum = world::combined(weightedReducedSum);
            localSpan.weightedDiabaticTemperatureSum = world::combined(weightedDiabaticSum);
            spanPointer[chunkIndex] = localSpan;
        });

    world::CompensatedSum totalSolidAngleSum{};
    world::CompensatedSum totalWeightedReducedSum{};
    world::CompensatedSum totalWeightedDiabaticSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunkSpan = spanPointer[chunkIndex];
        scan.minimumTemperatureKelvin = std::min(scan.minimumTemperatureKelvin, chunkSpan.minimumReducedKelvin);
        scan.maximumTemperatureKelvin = std::max(scan.maximumTemperatureKelvin, chunkSpan.maximumReducedKelvin);
        scan.minimumDiabaticTemperatureKelvin =
            std::min(scan.minimumDiabaticTemperatureKelvin, chunkSpan.minimumDiabaticKelvin);
        scan.maximumDiabaticTemperatureKelvin =
            std::max(scan.maximumDiabaticTemperatureKelvin, chunkSpan.maximumDiabaticKelvin);
        world::accumulate(totalSolidAngleSum, chunkSpan.solidAngleSum);
        world::accumulate(totalWeightedReducedSum, chunkSpan.weightedReducedTemperatureSum);
        world::accumulate(totalWeightedDiabaticSum, chunkSpan.weightedDiabaticTemperatureSum);
    }
    const double totalSolidAngle = world::combined(totalSolidAngleSum);
    scan.meanSeaLevelReducedTemperatureKelvin = totalSolidAngle > 0.0
                                                    ? (world::combined(totalWeightedReducedSum) / totalSolidAngle)
                                                    : meanSurfaceTemperatureKelvin;
    scan.meanDiabaticWindForcingTemperatureKelvin = totalSolidAngle > 0.0
                                                        ? (world::combined(totalWeightedDiabaticSum) / totalSolidAngle)
                                                        : meanSurfaceTemperatureKelvin;
    return scan;
}

// Computes the 1,800 km screened-Helmholtz smoothed regional thermal anomaly T* = (I - L^2 Laplacian)^-1 (T - T_zonal)
// alongside the 19-node zonal mean profile. Leaves smoothedAnomalyOut zeroed when temperatures are zonally uniform.
[[nodiscard]] inline bool computeSmoothedRegionalThermalAnomaly(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> surfaceTemperatureKelvin,
    double meanSurfaceTemperatureKelvin, double minimumTemperatureKelvin, double maximumTemperatureKelvin,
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
    scratchMemory::ScopedPooledVector<double> rawThermalAnomalyScratch(cellCount);
    auto& rawThermalAnomaly = rawThermalAnomalyScratch.get();
    rawThermalAnomaly.assign(cellCount, 0.0);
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

    // T* is a 1,800 km regional thermal anomaly (~10 K) driving a 30% Matsuno-Gill wind perturbation; 1e-6 relative
    // residual delivers ~2e-6 K accuracy (~1e-7 m/s wind precision) in 6 geometric V-cycle PCG iterations.
    static_cast<void>(sphericalMultigrid::solveScreenedHelmholtzScalar(
        grid, thermalAnomalySmoothingLengthMeters, rawThermalAnomaly, smoothedAnomalyOut, false, workQueue, 1.0e-6));
    return true;
}

} // namespace derivean::simulation::columnClimate::detail
