#pragma once

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/schema/LateralClimateSurfaceScan.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

[[nodiscard]] inline LateralClimateSurfaceScan& acquireThreadLocalLateralClimateSurfaceScan() noexcept {
    thread_local scratchMemory::ManagedThreadLocalScratch<LateralClimateSurfaceScan> sharedSurfaceScan{};
    return sharedSurfaceScan.get();
}

struct SurfaceScanChunkTotals {
    double totalAreaSquareMeters = 0.0;
    double liquidWaterAreaSquareMeters = 0.0;
    double weightedLiquidTemperature = 0.0;
    double deepOceanSolidAngle = 0.0;
    double weightedOceanSurfaceElevation = 0.0;
    double weightedCommittedMoisture = 0.0;
    std::uint32_t positiveCommittedMoistureCellCount = 0U;
};

inline void scanLateralClimateSurfaceStateInto(const planetColumns::PlanetColumns& columns, bool atmosphereActive,
                                               double meanSurfaceTemperatureKelvin,
                                               double totalSpatialSurfaceWaterMassKilograms,
                                               LateralClimateSurfaceScan& scan, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

    scan.waterDepthMeters.assign(cellCount, 0.0);
    scan.surfaceBoundaryHeightMeters.assign(cellCount, 0.0);
    scan.boilingThresholdKelvin = atmosphereActive
                                      ? columnHydrosphere::detail::computeEffectiveLocalBoilingThresholdKelvin(
                                            columns, meanSurfaceTemperatureKelvin)
                                      : 0.0;
    const double condensedBufferMass =
        atmosphereActive ? std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms) : 0.0;
    scan.hasCondensedSurfaceWater = (totalSpatialSurfaceWaterMassKilograms > 0.0) || (condensedBufferMass > 0.0);

    planetColumns::DeterministicChunkBuffer<SurfaceScanChunkTotals> chunkTotalsBuffer(chunkCount);
    SurfaceScanChunkTotals* chunkTotals = chunkTotalsBuffer.data();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const bool sampleCommittedMoisture =
        !columns.parameters.uniformInsolationControl &&
        (columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.size() == cellCount);
    const float* committedMoistureData =
        sampleCommittedMoisture ? columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.data() : nullptr;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum totalAreaSum{};
            world::CompensatedSum liquidAreaSum{};
            world::CompensatedSum weightedLiquidTemperatureSum{};
            world::CompensatedSum oceanSolidAngleSum{};
            world::CompensatedSum weightedOceanLevelSum{};
            world::CompensatedSum weightedMoistureSum{};
            std::uint32_t positiveMoistureCount = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const double waterDepth = (area > 0.0 && columns.waterMassKilograms[index] > 0.0)
                                              ? (columns.waterMassKilograms[index] / (area * waterDensity))
                                              : 0.0;
                const double boundaryHeight = columns.elevationMeters[index] + waterDepth;
                scan.waterDepthMeters[index] = waterDepth;
                scan.surfaceBoundaryHeightMeters[index] = boundaryHeight;
                world::accumulate(totalAreaSum, area);
                if (committedMoistureData != nullptr) {
                    const float rawMoisture = committedMoistureData[index];
                    const double localMoisture =
                        (std::isfinite(rawMoisture) && rawMoisture > 0.0F) ? static_cast<double>(rawMoisture) : 0.0;
                    if (localMoisture > 0.0) {
                        ++positiveMoistureCount;
                    }
                    world::accumulate(weightedMoistureSum, area * localMoisture);
                }

                const double temperature = columns.surfaceTemperatureKelvin[index];
                const bool subBoiling =
                    !columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, index) &&
                    !(scan.boilingThresholdKelvin > 0.0 && temperature > scan.boilingThresholdKelvin);
                if (waterDepth > 0.0 && subBoiling) {
                    world::accumulate(liquidAreaSum, area);
                    world::accumulate(weightedLiquidTemperatureSum, area * temperature);
                    if (waterDepth > minimumActiveOceanDepthMeters) {
                        const double solidAngle = grid.cellSolidAnglesSteradians[index];
                        world::accumulate(oceanSolidAngleSum, solidAngle);
                        world::accumulate(weightedOceanLevelSum, solidAngle * boundaryHeight);
                    }
                }
            }
            chunkTotals[chunkIndex] = SurfaceScanChunkTotals{
                .totalAreaSquareMeters = world::combined(totalAreaSum),
                .liquidWaterAreaSquareMeters = world::combined(liquidAreaSum),
                .weightedLiquidTemperature = world::combined(weightedLiquidTemperatureSum),
                .deepOceanSolidAngle = world::combined(oceanSolidAngleSum),
                .weightedOceanSurfaceElevation = world::combined(weightedOceanLevelSum),
                .weightedCommittedMoisture = world::combined(weightedMoistureSum),
                .positiveCommittedMoistureCellCount = positiveMoistureCount,
            };
        });

    world::CompensatedSum totalAreaSum{};
    world::CompensatedSum liquidAreaSum{};
    world::CompensatedSum weightedLiquidTemperatureSum{};
    world::CompensatedSum oceanSolidAngleSum{};
    world::CompensatedSum weightedOceanLevelSum{};
    world::CompensatedSum totalMoistureSum{};
    std::uint32_t totalPositiveMoistureCount = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalAreaSum, chunkTotals[chunkIndex].totalAreaSquareMeters);
        world::accumulate(liquidAreaSum, chunkTotals[chunkIndex].liquidWaterAreaSquareMeters);
        world::accumulate(weightedLiquidTemperatureSum, chunkTotals[chunkIndex].weightedLiquidTemperature);
        world::accumulate(oceanSolidAngleSum, chunkTotals[chunkIndex].deepOceanSolidAngle);
        world::accumulate(weightedOceanLevelSum, chunkTotals[chunkIndex].weightedOceanSurfaceElevation);
        world::accumulate(totalMoistureSum, chunkTotals[chunkIndex].weightedCommittedMoisture);
        totalPositiveMoistureCount += chunkTotals[chunkIndex].positiveCommittedMoistureCellCount;
    }

    const double totalArea = world::combined(totalAreaSum);
    const double liquidArea = world::combined(liquidAreaSum);
    const double deepOceanSolidAngle = world::combined(oceanSolidAngleSum);
    const double totalMoisture = world::combined(totalMoistureSum);
    scan.surfaceLiquidWaterAreaFraction = totalArea > 0.0 ? std::clamp(liquidArea / totalArea, 0.0, 1.0) : 0.0;
    scan.meanLiquidWaterTemperatureKelvin =
        liquidArea > 0.0 ? (world::combined(weightedLiquidTemperatureSum) / liquidArea) : meanSurfaceTemperatureKelvin;
    scan.seaLevelReferenceMeters =
        deepOceanSolidAngle > 0.0 ? (world::combined(weightedOceanLevelSum) / deepOceanSolidAngle) : 0.0;
    scan.meanCommittedPrecipitableWaterKilogramsPerSquareMeter =
        (totalPositiveMoistureCount > 0U && totalArea > 0.0 && totalMoisture > 0.0 && std::isfinite(totalMoisture))
            ? (totalMoisture / totalArea)
            : 0.0;
    scan.hasMeanCommittedPrecipitableWater = true;
}

[[nodiscard]] inline LateralClimateSurfaceScan scanLateralClimateSurfaceState(
    const planetColumns::PlanetColumns& columns, bool atmosphereActive, double meanSurfaceTemperatureKelvin,
    double totalSpatialSurfaceWaterMassKilograms, core::WorkQueue* workQueue) {
    LateralClimateSurfaceScan scan{};
    scanLateralClimateSurfaceStateInto(columns, atmosphereActive, meanSurfaceTemperatureKelvin,
                                       totalSpatialSurfaceWaterMassKilograms, scan, workQueue);
    return scan;
}

[[nodiscard]] inline double computeReferenceOceanPrecipitationRateMetersPerSecond(
    const LateralClimateSurfaceScan& surfaceScan, double surfacePressurePascals,
    double referenceSaturationPressure) noexcept {
    if (!surfaceScan.hasCondensedSurfaceWater || !(surfacePressurePascals > 0.0) ||
        !(referenceSaturationPressure > 0.0)) {
        return 0.0;
    }
    const double pressureActivation =
        math::evaluateSmoothStep(0.0, lapseRatePressureActivationUpperPascals, surfacePressurePascals);
    const double oceanSaturationPressure =
        columnAtmosphere::computeWaterSaturationVaporPressurePascals(surfaceScan.meanLiquidWaterTemperatureKelvin);
    const double oceanSaturationRatio =
        std::isfinite(oceanSaturationPressure)
            ? std::clamp(oceanSaturationPressure / referenceSaturationPressure, 0.0, 10.0)
            : 10.0;
    const double oceanFractionWeight = std::max(surfaceScan.surfaceLiquidWaterAreaFraction, 0.05);
    return columnHydrosphere::referenceEarthEvaporationMetersPerSecond * oceanSaturationRatio * oceanFractionWeight *
           pressureActivation;
}

[[nodiscard]] inline double evaluateTerrestrialSnowCoverForLandColumn(
    double surfaceTemperatureKelvin, double sineLatitude, double waterDepthMeters, bool molten,
    bool allowTerrestrialSnow, double referenceOceanPrecipitationRate, double pressureActivation,
    double referenceSaturationPressure, double committedMoistureRatio = 0.0) noexcept {
    if (!allowTerrestrialSnow || waterDepthMeters > 0.0 || molten ||
        surfaceTemperatureKelvin >= columnHydrosphere::cryosphereSnowfallTransitionUpperKelvin ||
        !(referenceOceanPrecipitationRate > 0.0)) {
        return 0.0;
    }
    double moistureAvailabilityWeight = 0.0;
    if (std::isfinite(committedMoistureRatio) && committedMoistureRatio > 0.0) {
        moistureAvailabilityWeight = std::clamp(committedMoistureRatio, terrestrialSnowMoistureModulationMinimumFactor,
                                                terrestrialSnowMoistureModulationMaximumFactor);
    } else {
        const double absoluteLatitudeDegrees =
            std::asin(std::clamp(std::abs(sineLatitude), 0.0, 1.0)) * (180.0 / std::numbers::pi);
        const double stormBeltOffset = (absoluteLatitudeDegrees - 52.0) / 28.0;
        const double tropicalBeltOffset = absoluteLatitudeDegrees / 18.0;
        moistureAvailabilityWeight = 0.35 + 0.55 * std::exp(-0.5 * stormBeltOffset * stormBeltOffset) +
                                     0.40 * std::exp(-0.5 * tropicalBeltOffset * tropicalBeltOffset);
    }
    const double grossPrecipitationRate = referenceOceanPrecipitationRate * moistureAvailabilityWeight;

    const double localSaturationPressure =
        columnAtmosphere::computeWaterSaturationVaporPressurePascals(surfaceTemperatureKelvin);
    const double saturationRatio = (std::isfinite(localSaturationPressure) && referenceSaturationPressure > 0.0)
                                       ? std::clamp(localSaturationPressure / referenceSaturationPressure, 0.0,
                                                    columnHydrosphere::maximumEvaporationSaturationMultiplier)
                                       : columnHydrosphere::maximumEvaporationSaturationMultiplier;
    const double liquidSublimationBlend =
        columnHydrosphere::frozenSublimationRateRatio +
        (1.0 - columnHydrosphere::frozenSublimationRateRatio) *
            math::evaluateSmoothStep(columnHydrosphere::sublimationPhaseTransitionLowerKelvin,
                                     columnHydrosphere::sublimationPhaseTransitionUpperKelvin,
                                     surfaceTemperatureKelvin);
    const double potentialEvaporationRate = columnHydrosphere::referenceEarthEvaporationMetersPerSecond *
                                            saturationRatio * liquidSublimationBlend * pressureActivation;
    return static_cast<double>(evaluateTerrestrialCryosphereEquilibrium(
                                   surfaceTemperatureKelvin, grossPrecipitationRate, potentialEvaporationRate)
                                   .equilibriumSnowIceFraction);
}

} // namespace derivean::simulation::columnClimate::detail
