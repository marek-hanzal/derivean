#pragma once

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate::detail {

// Evaluates the lower-troposphere Bowen-ratio sensible-heating contrast on subaerial, sub-boiling, non-molten land
// relative to evaporatively buffered open ocean (Gill 1980; Rodwell & Hoskins 2001; North, Mengel & Short 1983).
// Warm sunlit dry continents form thermal lows (+6..+9 K) driving clockwise NH / counter-clockwise SH oceanic
// subtropical anticyclones, while cold high-latitude continents (< 268 K) form radiative highs (-3..-4 K).
[[nodiscard]] inline double evaluateLandBowenDiabaticForcingKelvin(double surfaceTemperatureKelvin, double sineLatitude,
                                                                   double wetAreaFraction,
                                                                   double vegetationCanopyCoverFraction) noexcept {
    if (!std::isfinite(surfaceTemperatureKelvin) || !std::isfinite(wetAreaFraction) ||
        !(wetAreaFraction > landBowenContrastMinimumWetAreaFraction)) {
        return 0.0;
    }
    const double wetPlanetWeight = math::evaluateSmoothStep(landBowenContrastMinimumWetAreaFraction,
                                                            landBowenContrastFullWetAreaFraction, wetAreaFraction);
    const double clampedSineLatitude = std::clamp(sineLatitude, -1.0, 1.0);
    const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - clampedSineLatitude * clampedSineLatitude));
    const double warmLandFraction = math::evaluateSmoothStep(
        warmDryLandBowenLowerTemperatureKelvin, warmDryLandBowenUpperTemperatureKelvin, surfaceTemperatureKelvin);
    const double clampedCanopyCover =
        std::isfinite(vegetationCanopyCoverFraction) ? std::clamp(vegetationCanopyCoverFraction, 0.0, 1.0) : 0.0;
    const double drySensiblePartition = 1.0 - landBowenVegetationTranspirationReduction * clampedCanopyCover;
    const double warmThermalLowAnomalyKelvin = warmDryLandBowenDiabaticForcingKelvin * wetPlanetWeight *
                                               cosineLatitude * warmLandFraction * drySensiblePartition;

    const double coldLandFraction =
        1.0 - math::evaluateSmoothStep(coldContinentRadiativeHighLowerTemperatureKelvin,
                                       coldContinentRadiativeHighUpperTemperatureKelvin, surfaceTemperatureKelvin);
    const double coldRadiativeHighAnomalyKelvin =
        -coldContinentRadiativeHighForcingKelvin * wetPlanetWeight * std::abs(clampedSineLatitude) * coldLandFraction;
    return warmThermalLowAnomalyKelvin + coldRadiativeHighAnomalyKelvin;
}

[[nodiscard]] inline double evaluateColumnBowenDiabaticTemperatureShiftKelvin(
    const planetColumns::PlanetColumns& columns, std::size_t cellIndex, bool hasSurfaceWater,
    double seaLevelReducedTemperatureKelvin, double boilingThresholdKelvin, double wetAreaFraction) noexcept {
    if (hasSurfaceWater) {
        return 0.0;
    }
    const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
    if (columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, cellIndex) ||
        (boilingThresholdKelvin > 0.0 && surfaceTemperature > boilingThresholdKelvin)) {
        return 0.0;
    }
    double canopyCoverFraction = 0.0;
    if (columns.parameters.enableBiosphere) {
        const double vegetationDensity =
            columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(columns, cellIndex);
        canopyCoverFraction = columnBiosphere::evaluateColumnVegetationTraits(vegetationDensity).canopyCoverFraction;
    }
    return evaluateLandBowenDiabaticForcingKelvin(seaLevelReducedTemperatureKelvin,
                                                  columns.grid->cellDirections[cellIndex].coordinateY, wetAreaFraction,
                                                  canopyCoverFraction);
}

// Applies resolution-independent dimensionless mountain-height (inverse Froude number H_hat = N * Delta_h / max(U, 2))
// cross-ridge mechanical wind blocking: blockingFraction = H_hat^2 / (1 + H_hat^2) (Smith & Barstad 2004; Roe 2005).
inline void applyDimensionlessMountainWindBlocking(double elevationAboveSeaLevelMeters, double cellSpacingMeters,
                                                   double slopeEast, double slopeNorth, double& windEastInOut,
                                                   double& windNorthInOut) noexcept {
    const double slopeMagnitude = std::hypot(slopeEast, slopeNorth);
    if (!(slopeMagnitude > 1.0e-12) || !(elevationAboveSeaLevelMeters > orographicBoundaryLayerClearanceLowerMeters)) {
        return;
    }
    const double boundaryLayerClearance =
        math::evaluateSmoothStep(orographicBoundaryLayerClearanceLowerMeters,
                                 orographicBoundaryLayerClearanceUpperMeters, elevationAboveSeaLevelMeters);
    const double oneCellReliefMeters =
        std::min(elevationAboveSeaLevelMeters, slopeMagnitude * std::max(cellSpacingMeters, 1.0));
    const double slopeProminenceGate = math::evaluateSmoothStep(0.0, orographicProminenceSlopeScale, slopeMagnitude);
    const double effectiveBarrierHeightMeters =
        boundaryLayerClearance * std::max(oneCellReliefMeters, elevationAboveSeaLevelMeters * slopeProminenceGate);
    if (!(effectiveBarrierHeightMeters > 0.0)) {
        return;
    }
    const double ambientWindSpeed = std::hypot(windEastInOut, windNorthInOut);
    const double inverseFroudeNumber = (orographicBruntVaisalaFrequencyPerSecond * effectiveBarrierHeightMeters) /
                                       std::max(ambientWindSpeed, orographicBlockingMinimumWindSpeedMetersPerSecond);
    const double inverseFroudeSquared = inverseFroudeNumber * inverseFroudeNumber;
    const double blockingFraction = inverseFroudeSquared / (1.0 + inverseFroudeSquared);
    const double normalEast = slopeEast / slopeMagnitude;
    const double normalNorth = slopeNorth / slopeMagnitude;
    const double crossRidgeWind = windEastInOut * normalEast + windNorthInOut * normalNorth;
    const double blockedCrossWind = blockingFraction * crossRidgeWind;
    windEastInOut -= blockedCrossWind * normalEast;
    windNorthInOut -= blockedCrossWind * normalNorth;
}

// Smoothly equalizes atmospheric streamfunction across high mountain ridges (> 800 m) via deterministic double-buffered
// Jacobi passes so streamlines u = n x grad(psi) deflect around tall cordilleras while preserving exact divergence-free
// dual-edge fluxes Q_atm[e] = H_adv * (psi_start - psi_end) (sum s_{i,e} Q_atm[e] == 0 to < 1e-14, bitwise 1T == NT).
inline void applyTopographicStreamfunctionDeflection(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                     std::span<const double> surfaceBoundaryHeightMeters,
                                                     double seaLevelReferenceMeters,
                                                     std::vector<double>& streamfunctionInOut,
                                                     core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || surfaceBoundaryHeightMeters.size() != cellCount || streamfunctionInOut.size() != cellCount) {
        return;
    }

    scratchMemory::ScopedPooledVector<double> barrierWeightsScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> scratchStreamfunctionScratch(cellCount);
    auto& barrierWeights = barrierWeightsScratch.get();
    auto& scratchStreamfunction = scratchStreamfunctionScratch.get();
    barrierWeights.assign(cellCount, 0.0);

    bool hasHighTerrainBarrier = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double heightAboveSeaLevel =
            std::max(0.0, surfaceBoundaryHeightMeters[cellIndex] - seaLevelReferenceMeters);
        if (heightAboveSeaLevel > orographicStreamfunctionDeflectionLowerMeters) {
            barrierWeights[cellIndex] =
                math::evaluateSmoothStep(orographicStreamfunctionDeflectionLowerMeters,
                                         orographicStreamfunctionDeflectionUpperMeters, heightAboveSeaLevel);
            hasHighTerrainBarrier = true;
        }
    }
    if (!hasHighTerrainBarrier) {
        return;
    }

    scratchStreamfunction.resize(cellCount);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    std::vector<double>* readBuffer = &streamfunctionInOut;
    std::vector<double>* writeBuffer = &scratchStreamfunction;
    for (std::uint32_t iteration = 0U; iteration < orographicStreamfunctionDeflectionIterations; ++iteration) {
        const double* sourceData = readBuffer->data();
        double* targetData = writeBuffer->data();
        const double* barrierWeightData = barrierWeights.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double barrierWeight = barrierWeightData[cellIndex];
                    const double selfStreamfunction = sourceData[cellIndex];
                    if (!(barrierWeight > 0.0)) {
                        targetData[cellIndex] = selfStreamfunction;
                        continue;
                    }
                    double weightedNeighborSum = 0.0;
                    double totalWeight = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
                        if (neighborIndex < cellCount) {
                            const double neighborWeight = 1.0 + 3.0 * barrierWeightData[neighborIndex];
                            weightedNeighborSum += neighborWeight * sourceData[neighborIndex];
                            totalWeight += neighborWeight;
                        }
                    }
                    const double neighborMean =
                        totalWeight > 0.0 ? (weightedNeighborSum / totalWeight) : selfStreamfunction;
                    const double blend = orographicStreamfunctionDeflectionBlendStrength * barrierWeight;
                    targetData[cellIndex] = selfStreamfunction + blend * (neighborMean - selfStreamfunction);
                }
            });
        std::swap(readBuffer, writeBuffer);
    }
    if (readBuffer != &streamfunctionInOut) {
        streamfunctionInOut = *readBuffer;
    }
}

} // namespace derivean::simulation::columnClimate::detail
