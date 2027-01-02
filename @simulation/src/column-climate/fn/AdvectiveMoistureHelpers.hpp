// Cohesive loop-fused Highway SIMD atmospheric moisture transport field preparer (346 lines; see docs/credits.md:
// Highway). Fuses sea-level datum calculation into Pass 1, uses precomputed static Hadley/Ferrel overturning weights,
// and batches convergence/thermal/orographic tanh calls across 64-column aligned tiles via Highway SIMD.
#pragma once

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/TopographicBarrierHelpers.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "scratch-memory/schema/CacheLineAlignedAllocator.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

// Lower-tropospheric (~850 hPa) moisture-transport wind fraction, condensation rainout parameters, and solver controls
// (Trenberth 1998; Smith & Barstad 2004 JAS 61; Roe 2005; Gill 1982; Hartmann 2016; docs/credits.md).
inline constexpr double lowerTroposphereMoistureWindFraction = 0.55;
inline constexpr double minimumMoistureRainoutRateFraction = 0.08;
inline constexpr double orographicUpliftCondensationScaleHeightMeters = 1350.0;
inline constexpr double maximumOrographicRainoutBoostMultiplier = 8.0;
inline constexpr double foehnDescentSuppressionVelocityScaleMetersPerSecond = 0.012;
inline constexpr double atmosphericWindConvergenceScalePerSecond = 2.0e-6;
inline constexpr double atmosphericWindConvergenceModulationAmplitude = 0.50;
// Clausius-Clapeyron synoptic thermal-advection e-folding scale: ~1 K/day (~8 K over Trenberth's 9-day residence time
// halves saturation vapor pressure via exp(-0.068 * Delta T); Gill 1982; Hartmann 2016).
inline constexpr double thermalAdvectionCondensationScaleKelvinPerSecond = 1.0e-5;
inline constexpr double thermalAdvectionCoolingRainoutBoostAmplitude = 0.80;
inline constexpr double thermalAdvectionWarmingRainoutSuppressionAmplitude = 0.78;
inline constexpr double moistureTransportSolverRelativeTolerance = 1.0e-13;
inline constexpr std::uint32_t moistureTransportSolverMaximumIterations = 600U;

struct PreparedMoistureTransportFields {
    scratchMemory::CacheLineAlignedVector<double> edgeNormalMoistureVelocityMetersPerSecond;
    scratchMemory::CacheLineAlignedVector<double> rainoutRatePerSecond;
    scratchMemory::CacheLineAlignedVector<double> netRainoutRatePerSecond;
    scratchMemory::CacheLineAlignedVector<double> airSurfaceElevationMeters;
    scratchMemory::CacheLineAlignedVector<std::uint8_t> subaerialLandMask;
    std::vector<core::Vector3Double> moistureWindVectors;
    double seaLevelReferenceMeters = 0.0;
    bool hasActiveStomatalRecycling = false;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumEdgeCapacity) noexcept {
        scratchMemory::borrowPooledVector(edgeNormalMoistureVelocityMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(rainoutRatePerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(netRainoutRatePerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(airSurfaceElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(subaerialLandMask, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(moistureWindVectors, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(edgeNormalMoistureVelocityMetersPerSecond);
        scratchMemory::returnPooledVector(rainoutRatePerSecond);
        scratchMemory::returnPooledVector(netRainoutRatePerSecond);
        scratchMemory::returnPooledVector(airSurfaceElevationMeters);
        scratchMemory::returnPooledVector(subaerialLandMask);
        scratchMemory::returnPooledVector(moistureWindVectors);
    }
};

inline void evaluateHyperbolicTangentTileHighway(const double* input, double* output, std::size_t count) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    for (std::size_t offset = 0U; offset < count; offset += laneCount) {
        highway::Store(highway::Tanh(doubleTag, highway::Load(doubleTag, input + offset)), doubleTag, output + offset);
    }
}

inline void prepareMoistureTransportFields(const planetColumns::PlanetColumns& columns,
                                           const VoronoiDualEdgeTopology& dualTopology,
                                           const TwoDimensionalSurfaceWindField& surfaceWindField,
                                           std::span<const double> bedrockElevationMeters,
                                           std::span<const std::uint8_t> subBoilingMask, bool isotropicControl,
                                           PreparedMoistureTransportFields& preparedOut, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const double baselineRainoutRatePerSecond = 1.0 / atmosphericMoistureResidenceTimeSeconds;
    const double minimumRainoutRatePerSecond = minimumMoistureRainoutRateFraction * baselineRainoutRatePerSecond;

    preparedOut.edgeNormalMoistureVelocityMetersPerSecond.assign(edgeCount, 0.0);
    preparedOut.rainoutRatePerSecond.assign(cellCount, baselineRainoutRatePerSecond);
    preparedOut.netRainoutRatePerSecond.assign(cellCount, baselineRainoutRatePerSecond);
    preparedOut.seaLevelReferenceMeters = 0.0;
    preparedOut.hasActiveStomatalRecycling = false;
    if (isotropicControl) {
        return;
    }

    const bool hasWindField = surfaceWindField.windEastMetersPerSecond.size() == cellCount &&
                              surfaceWindField.windNorthMetersPerSecond.size() == cellCount;
    const std::span<const double> activeBedrockElevations = bedrockElevationMeters.size() == cellCount
                                                                ? bedrockElevationMeters
                                                                : std::span<const double>(columns.elevationMeters);
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const bool useFullMask = subBoilingMask.empty();

    preparedOut.airSurfaceElevationMeters.resize(cellCount);
    preparedOut.subaerialLandMask.resize(cellCount);
    preparedOut.moistureWindVectors.resize(cellCount);
    planetColumns::DeterministicChunkBuffer<double> chunkSolidAngle(cellChunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightedElevation(cellChunkCount, 0.0);
    double* solidAnglePointer = chunkSolidAngle.data();
    double* weightedElevationPointer = chunkWeightedElevation.data();

    // Fused Pass 1: air-surface elevation, subaerial land mask, 3D moisture wind vector, and deep-ocean sea-level
    // datum (eliminates a full-planet DRAM pass and WorkQueue barrier).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSolidAngle{};
            world::CompensatedSum localWeightedElevation{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const bool hasSurfaceWater = columns.waterMassKilograms[index] > 0.0 && cellArea > 0.0;
                const double waterDepthMeters =
                    hasSurfaceWater ? (columns.waterMassKilograms[index] / (cellArea * waterDensity)) : 0.0;
                const double airElevation = hasSurfaceWater ? (columns.elevationMeters[index] + waterDepthMeters)
                                                            : activeBedrockElevations[index];
                preparedOut.subaerialLandMask[index] = hasSurfaceWater ? 0U : 1U;
                preparedOut.airSurfaceElevationMeters[index] = airElevation;
                if (hasWindField) {
                    const double scale = lowerTroposphereMoistureWindFraction;
                    preparedOut.moistureWindVectors[index] =
                        core::addVectors(core::scaleVector(grid.cellEastTangents[index],
                                                           scale * surfaceWindField.windEastMetersPerSecond[index]),
                                         core::scaleVector(grid.cellNorthTangents[index],
                                                           scale * surfaceWindField.windNorthMetersPerSecond[index]));
                } else {
                    preparedOut.moistureWindVectors[index] = core::Vector3Double{};
                }
                if ((useFullMask || subBoilingMask[index] != 0U) && waterDepthMeters > minimumActiveOceanDepthMeters) {
                    const double solidAngle = grid.cellSolidAnglesSteradians[index];
                    world::accumulate(localSolidAngle, solidAngle);
                    world::accumulate(localWeightedElevation, solidAngle * airElevation);
                }
            }
            solidAnglePointer[chunkIndex] = world::combined(localSolidAngle);
            weightedElevationPointer[chunkIndex] = world::combined(localWeightedElevation);
        });
    const double totalOceanSolidAngle = planetColumns::sumDeterministicChunkTotals(chunkSolidAngle.span());
    const double totalWeightedElevation = planetColumns::sumDeterministicChunkTotals(chunkWeightedElevation.span());
    preparedOut.seaLevelReferenceMeters = (totalOceanSolidAngle > 0.0 && std::isfinite(totalWeightedElevation))
                                              ? (totalWeightedElevation / totalOceanSolidAngle)
                                              : 0.0;

    if (hasWindField) {
        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t edgeIndex = beginIndex; edgeIndex < endIndex; ++edgeIndex) {
                    const auto& edge = grid.edges[edgeIndex];
                    preparedOut.edgeNormalMoistureVelocityMetersPerSecond[edgeIndex] =
                        0.5 * (core::computeDotProduct(preparedOut.moistureWindVectors[edge.firstCellIndex],
                                                       edge.outwardTangentFromFirst) -
                               core::computeDotProduct(preparedOut.moistureWindVectors[edge.secondCellIndex],
                                                       edge.outwardTangentFromSecond));
                }
            });
    }

    const std::span<const double> horizontalThermalAdvectionTemperature =
        surfaceWindField.seaLevelReducedTemperatureKelvin.size() == cellCount
            ? std::span<const double>(surfaceWindField.seaLevelReducedTemperatureKelvin)
            : std::span<const double>(columns.surfaceTemperatureKelvin);
    const bool enableStomatalRecycling = columns.parameters.enableBiosphere;
    const double maximumOrographicAddition = maximumOrographicRainoutBoostMultiplier * baselineRainoutRatePerSecond;
    const double inverseOrographicVelocityScale =
        1.0 / (orographicUpliftCondensationScaleHeightMeters * maximumOrographicAddition);
    const double inverseConvergenceScale = 1.0 / atmosphericWindConvergenceScalePerSecond;
    const double inverseThermalScale = 1.0 / thermalAdvectionCondensationScaleKelvinPerSecond;
    std::atomic<bool> anyStomatalRecycling{false};

    const auto* edgesData = grid.edges.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            constexpr std::size_t tileColumnCount = 64U;
            alignas(64) std::array<double, tileColumnCount> convergenceArgumentTile{};
            alignas(64) std::array<double, tileColumnCount> thermalArgumentTile{};
            alignas(64) std::array<double, tileColumnCount> orographicArgumentTile{};
            alignas(64) std::array<double, tileColumnCount> convergenceHyperbolicTangentTile{};
            alignas(64) std::array<double, tileColumnCount> thermalHyperbolicTangentTile{};
            alignas(64) std::array<double, tileColumnCount> orographicHyperbolicTangentTile{};
            alignas(64) std::array<double, tileColumnCount> hadleyOverturningTile{};
            alignas(64) std::array<double, tileColumnCount> foehnSuppressionTile{};
            bool chunkHasRecycling = false;

            for (std::size_t tileBegin = beginIndex; tileBegin < endIndex; tileBegin += tileColumnCount) {
                const std::size_t tileCount = std::min(tileColumnCount, endIndex - tileBegin);
                bool anyOrographicInTile = false;
                for (std::size_t offset = 0U; offset < tileCount; ++offset) {
                    const std::size_t index = tileBegin + offset;
                    if (index + voronoiLargeEdgeGatherPrefetchLookahead < endIndex) {
                        const std::size_t lookaheadIndex = index + voronoiLargeEdgeGatherPrefetchLookahead;
                        if (useFullMask || subBoilingMask[lookaheadIndex] != 0U) {
                            prefetchCellIncidentLargeEdgesLowLocality(grid, lookaheadIndex, edgesData);
                        }
                    }
                    if (!useFullMask && subBoilingMask[index] == 0U) {
                        convergenceArgumentTile[offset] = 0.0;
                        thermalArgumentTile[offset] = 0.0;
                        orographicArgumentTile[offset] = 0.0;
                        hadleyOverturningTile[offset] = 0.0;
                        foehnSuppressionTile[offset] = 1.0;
                        continue;
                    }
                    const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                    double divergenceVolumeRate = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                        const double incidentSign = static_cast<double>(grid.cellIncidentEdgeSigns[index][slot]);
                        const double edgeLengthMeters = grid.edges[edgeIndex].edgeArcRadians * planetRadiusMeters;
                        divergenceVolumeRate += incidentSign *
                                                preparedOut.edgeNormalMoistureVelocityMetersPerSecond[edgeIndex] *
                                                edgeLengthMeters;
                    }
                    const double windConvergencePerSecond = -divergenceVolumeRate / cellArea;
                    const double moistureEast =
                        hasWindField
                            ? (lowerTroposphereMoistureWindFraction * surfaceWindField.windEastMetersPerSecond[index])
                            : 0.0;
                    const double moistureNorth =
                        hasWindField
                            ? (lowerTroposphereMoistureWindFraction * surfaceWindField.windNorthMetersPerSecond[index])
                            : 0.0;

                    double temperatureGradientEast = 0.0;
                    double temperatureGradientNorth = 0.0;
                    computeCellSurfaceTangentGradient(dualTopology, horizontalThermalAdvectionTemperature, index,
                                                      temperatureGradientEast, temperatureGradientNorth);
                    const double thermalAdvectionCooling =
                        -(moistureEast * temperatureGradientEast + moistureNorth * temperatureGradientNorth);

                    convergenceArgumentTile[offset] = windConvergencePerSecond * inverseConvergenceScale;
                    thermalArgumentTile[offset] = thermalAdvectionCooling * inverseThermalScale;

                    const double ascentSubsidenceRelief =
                        std::max(0.0, windConvergencePerSecond) * inverseConvergenceScale +
                        std::max(0.0, thermalAdvectionCooling) * inverseThermalScale;
                    const double subtropicalSubsidenceGate = 1.0 / (1.0 + 1.5 * ascentSubsidenceRelief);
                    const auto& cellWeights = dualTopology.cells[index];
                    hadleyOverturningTile[offset] =
                        cellWeights.hadleyAscentTimesPolarTaper *
                        (1.0 - subtropicalSubsidenceGate * cellWeights.hadleySubtropicalSubsidenceWeight);

                    double orographicArgument = 0.0;
                    double foehnSuppressionFactor = 1.0;
                    if (preparedOut.subaerialLandMask[index] != 0U && hasWindField) {
                        double elevationGradientEast = 0.0;
                        double elevationGradientNorth = 0.0;
                        computeCellSurfaceTangentGradient(dualTopology, preparedOut.airSurfaceElevationMeters, index,
                                                          elevationGradientEast, elevationGradientNorth);
                        const double orographicVerticalVelocity =
                            moistureEast * elevationGradientEast + moistureNorth * elevationGradientNorth;
                        if (orographicVerticalVelocity > 0.0) {
                            orographicArgument = orographicVerticalVelocity * inverseOrographicVelocityScale;
                            anyOrographicInTile = true;
                        } else if (orographicVerticalVelocity < 0.0) {
                            foehnSuppressionFactor =
                                1.0 / (1.0 + (-orographicVerticalVelocity) /
                                                 foehnDescentSuppressionVelocityScaleMetersPerSecond);
                        }
                    }
                    orographicArgumentTile[offset] = orographicArgument;
                    foehnSuppressionTile[offset] = foehnSuppressionFactor;
                }

                evaluateHyperbolicTangentTileHighway(convergenceArgumentTile.data(),
                                                     convergenceHyperbolicTangentTile.data(), tileCount);
                evaluateHyperbolicTangentTileHighway(thermalArgumentTile.data(), thermalHyperbolicTangentTile.data(),
                                                     tileCount);
                if (anyOrographicInTile) {
                    evaluateHyperbolicTangentTileHighway(orographicArgumentTile.data(),
                                                         orographicHyperbolicTangentTile.data(), tileCount);
                }

                for (std::size_t offset = 0U; offset < tileCount; ++offset) {
                    const std::size_t index = tileBegin + offset;
                    if (!useFullMask && subBoilingMask[index] == 0U) {
                        preparedOut.rainoutRatePerSecond[index] = 0.0;
                        preparedOut.netRainoutRatePerSecond[index] = 0.0;
                        continue;
                    }
                    const double convergenceFactor =
                        1.0 + atmosphericWindConvergenceModulationAmplitude * convergenceHyperbolicTangentTile[offset];
                    const double scaledThermalSignal = thermalHyperbolicTangentTile[offset];
                    const double thermalCondensationFactor =
                        1.0 + (scaledThermalSignal >= 0.0 ? thermalAdvectionCoolingRainoutBoostAmplitude
                                                          : thermalAdvectionWarmingRainoutSuppressionAmplitude) *
                                  scaledThermalSignal;
                    const double orographicAddition =
                        (anyOrographicInTile && orographicArgumentTile[offset] > 0.0)
                            ? (maximumOrographicAddition * orographicHyperbolicTangentTile[offset])
                            : 0.0;
                    const double grossRainoutRate =
                        std::max(minimumRainoutRatePerSecond,
                                 baselineRainoutRatePerSecond * (convergenceFactor * hadleyOverturningTile[offset]) *
                                         thermalCondensationFactor * foehnSuppressionTile[offset] +
                                     orographicAddition);
                    const double stomatalRecyclingFraction =
                        enableStomatalRecycling
                            ? columnBiosphere::evaluateStomatalEvapotranspirationRecyclingFraction(
                                  columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(columns,
                                                                                                               index),
                                  columns.surfaceTemperatureKelvin[index], preparedOut.subaerialLandMask[index] == 0U)
                            : 0.0;
                    preparedOut.rainoutRatePerSecond[index] = grossRainoutRate;
                    preparedOut.netRainoutRatePerSecond[index] = grossRainoutRate * (1.0 - stomatalRecyclingFraction);
                    chunkHasRecycling |= (stomatalRecyclingFraction > 0.0);
                }
            }
            if (chunkHasRecycling) {
                anyStomatalRecycling.store(true, std::memory_order_relaxed);
            }
        });
    preparedOut.hasActiveStomatalRecycling = anyStomatalRecycling.load(std::memory_order_relaxed);
}

} // namespace derivean::simulation::columnClimate::detail
