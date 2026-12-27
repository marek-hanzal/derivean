#pragma once

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/TopographicBarrierHelpers.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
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
    std::vector<double> edgeNormalMoistureVelocityMetersPerSecond;
    std::vector<double> rainoutRatePerSecond;
    std::vector<double> netRainoutRatePerSecond;
    std::vector<double> airSurfaceElevationMeters;
    std::vector<std::uint8_t> subaerialLandMask;
    std::vector<core::Vector3Double> moistureWindVectors;
    double seaLevelReferenceMeters = 0.0;
    bool hasActiveStomatalRecycling = false;
};

[[nodiscard]] inline double evaluateHadleyFerrelOverturningFactor(double absoluteLatitudeDegrees,
                                                                  double subtropicalSubsidenceGate) noexcept {
    // Mild background overturning modulation paired with convergence/ascent subsidence relief (Gill 1982).
    const double intertropicalOffset = absoluteLatitudeDegrees / 12.0;
    const double stormTrackOffset = (absoluteLatitudeDegrees - 50.0) / 12.0;
    const double subtropicalOffset = (absoluteLatitudeDegrees - 27.0) / 7.5;
    const double ascent = 0.68 + 0.32 * std::exp(-0.5 * intertropicalOffset * intertropicalOffset) +
                          0.28 * std::exp(-0.5 * stormTrackOffset * stormTrackOffset);
    const double subsidence =
        1.0 - 0.34 * subtropicalSubsidenceGate * std::exp(-0.5 * subtropicalOffset * subtropicalOffset);
    const double polarTaper = 0.42 + 0.58 * (1.0 - math::evaluateSmoothStep(66.0, 86.0, absoluteLatitudeDegrees));
    return ascent * subsidence * polarTaper;
}

[[nodiscard]] inline double evaluateThermalAdvectionCondensationFactor(
    double thermalAdvectionCoolingKelvinPerSecond) noexcept {
    const double scaledSignal =
        std::tanh(thermalAdvectionCoolingKelvinPerSecond / thermalAdvectionCondensationScaleKelvinPerSecond);
    return 1.0 + (scaledSignal >= 0.0 ? thermalAdvectionCoolingRainoutBoostAmplitude
                                      : thermalAdvectionWarmingRainoutSuppressionAmplitude) *
                     scaledSignal;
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
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    preparedOut.airSurfaceElevationMeters.assign(cellCount, 0.0);
    preparedOut.subaerialLandMask.assign(cellCount, 0U);
    preparedOut.moistureWindVectors.assign(cellCount, core::Vector3Double{});
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const bool hasSurfaceWater = columns.waterMassKilograms[index] > 0.0 && cellArea > 0.0;
                preparedOut.subaerialLandMask[index] = hasSurfaceWater ? 0U : 1U;
                preparedOut.airSurfaceElevationMeters[index] =
                    hasSurfaceWater ? (columns.elevationMeters[index] +
                                       columns.waterMassKilograms[index] / (cellArea * waterDensity))
                                    : activeBedrockElevations[index];
                if (hasWindField) {
                    const double scale = lowerTroposphereMoistureWindFraction;
                    preparedOut.moistureWindVectors[index] =
                        core::addVectors(core::scaleVector(grid.cellEastTangents[index],
                                                           scale * surfaceWindField.windEastMetersPerSecond[index]),
                                         core::scaleVector(grid.cellNorthTangents[index],
                                                           scale * surfaceWindField.windNorthMetersPerSecond[index]));
                }
            }
        });
    preparedOut.seaLevelReferenceMeters = computeSubBoilingOceanSeaLevelReferenceMeters(
        columns, preparedOut.airSurfaceElevationMeters, subBoilingMask, workQueue);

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
    const bool useFullMask = subBoilingMask.empty();
    const bool enableStomatalRecycling = columns.parameters.enableBiosphere;
    std::atomic<bool> anyStomatalRecycling{false};
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            bool chunkHasRecycling = false;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (!useFullMask && subBoilingMask[index] == 0U) {
                    preparedOut.rainoutRatePerSecond[index] = 0.0;
                    preparedOut.netRainoutRatePerSecond[index] = 0.0;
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
                const double convergenceFactor =
                    1.0 + atmosphericWindConvergenceModulationAmplitude *
                              std::tanh(windConvergencePerSecond / atmosphericWindConvergenceScalePerSecond);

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
                const double thermalCondensationFactor =
                    evaluateThermalAdvectionCondensationFactor(thermalAdvectionCooling);

                // Local convergence or moist cooling ascent lifts Hadley subtropical subsidence organically (Gill
                // 1982).
                const double ascentSubsidenceRelief =
                    std::max(0.0, windConvergencePerSecond) / atmosphericWindConvergenceScalePerSecond +
                    std::max(0.0, thermalAdvectionCooling) / thermalAdvectionCondensationScaleKelvinPerSecond;
                const double subtropicalSubsidenceGate = 1.0 / (1.0 + 1.5 * ascentSubsidenceRelief);
                const double dynamicalFactor =
                    convergenceFactor *
                    evaluateHadleyFerrelOverturningFactor(dualTopology.cells[index].absoluteLatitudeDegrees,
                                                          subtropicalSubsidenceGate);

                double orographicRainoutAdditionPerSecond = 0.0;
                double foehnSuppressionFactor = 1.0;
                if (preparedOut.subaerialLandMask[index] != 0U && hasWindField) {
                    double elevationGradientEast = 0.0;
                    double elevationGradientNorth = 0.0;
                    computeCellSurfaceTangentGradient(dualTopology, preparedOut.airSurfaceElevationMeters, index,
                                                      elevationGradientEast, elevationGradientNorth);
                    const double orographicVerticalVelocity =
                        moistureEast * elevationGradientEast + moistureNorth * elevationGradientNorth;
                    const double maximumOrographicAddition =
                        maximumOrographicRainoutBoostMultiplier * baselineRainoutRatePerSecond;
                    orographicRainoutAdditionPerSecond =
                        maximumOrographicAddition *
                        std::tanh(std::max(0.0, orographicVerticalVelocity) /
                                  (orographicUpliftCondensationScaleHeightMeters * maximumOrographicAddition));
                    foehnSuppressionFactor = 1.0 / (1.0 + std::max(0.0, -orographicVerticalVelocity) /
                                                              foehnDescentSuppressionVelocityScaleMetersPerSecond);
                }

                const double grossRainoutRate =
                    std::max(minimumRainoutRatePerSecond, baselineRainoutRatePerSecond * dynamicalFactor *
                                                                  thermalCondensationFactor * foehnSuppressionFactor +
                                                              orographicRainoutAdditionPerSecond);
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
            if (chunkHasRecycling) {
                anyStomatalRecycling.store(true, std::memory_order_relaxed);
            }
        });
    preparedOut.hasActiveStomatalRecycling = anyStomatalRecycling.load(std::memory_order_relaxed);
}

} // namespace derivean::simulation::columnClimate::detail
