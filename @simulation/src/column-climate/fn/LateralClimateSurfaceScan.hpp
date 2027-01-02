// Cohesive Google Highway SIMD lateral-climate surface state scanner (333 lines; see docs/credits.md: Google Highway):
// computes water depth, boundary height, sub-boiling ocean means, and committed moisture in one parallel pass.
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
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

#include <hwy/highway.h>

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

    const double* cellAreas = grid.cellAreasSquareMeters.data();
    const double* solidAngles = grid.cellSolidAnglesSteradians.data();
    const double* waterMassData = columns.waterMassKilograms.data();
    const double* elevationData = columns.elevationMeters.data();
    const double* surfaceTemperatureData = columns.surfaceTemperatureKelvin.data();
    const double* surfaceLiquidFractionData = columns.surfaceLiquidFraction.data();
    const double* lithosphereThicknessData = columns.lithosphereThicknessMeters.data();
    double* waterDepthOut = scan.waterDepthMeters.data();
    double* boundaryHeightOut = scan.surfaceBoundaryHeightMeters.data();
    const double boilingThreshold = scan.boilingThresholdKelvin;
    const bool hasBoilingThreshold = boilingThreshold > 0.0;
    const bool hasLiquidFraction = columns.surfaceLiquidFraction.size() == cellCount;
    const bool hasLithosphere = columns.lithosphereThicknessMeters.size() == cellCount;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const highway::Rebind<float, highway::ScalableTag<double>> floatTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto zero = highway::Zero(doubleTag);
            const auto one = highway::Set(doubleTag, 1.0);
            const auto inverseWaterDensity = highway::Set(doubleTag, 1.0 / waterDensity);
            const auto activeOceanDepthFloor = highway::Set(doubleTag, minimumActiveOceanDepthMeters);
            const auto boilingThresholdVector = highway::Set(doubleTag, boilingThreshold);
            const auto criticalWaterTemperature =
                highway::Set(doubleTag, columnAtmosphere::waterCriticalPointTemperatureKelvin);
            const auto accessibleLidTemperature =
                highway::Set(doubleTag, planetColumns::surfaceAccessibleFluidLidTemperatureKelvin);
            const auto meltPercolationThreshold = highway::Set(doubleTag, planetColumns::crustMeltPercolationThreshold);
            const auto accessibleLidThickness =
                highway::Set(doubleTag, planetColumns::surfaceAccessibleFluidLidThicknessMeters);
            const bool checkMoltenOrSupercritical = columns.parameters.enableAtmosphere;

            world::CompensatedSum totalAreaSum{};
            world::CompensatedSum liquidAreaSum{};
            world::CompensatedSum weightedLiquidTemperatureSum{};
            world::CompensatedSum oceanSolidAngleSum{};
            world::CompensatedSum weightedOceanLevelSum{};
            world::CompensatedSum weightedMoistureSum{};
            std::uint32_t positiveMoistureCount = 0U;

            std::size_t index = beginIndex;
            if (laneCount <= 16U && hasLiquidFraction && hasLithosphere) {
                planetColumns::HighwayCompensatedAccumulator totalAreaAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator liquidAreaAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator weightedLiquidTemperatureAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator oceanSolidAngleAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator weightedOceanLevelAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator weightedMoistureAccumulator(doubleTag);
                for (; index + laneCount <= endIndex; index += laneCount) {
                    const auto area = highway::Max(zero, highway::LoadU(doubleTag, cellAreas + index));
                    const auto waterMass = highway::LoadU(doubleTag, waterMassData + index);
                    const auto hasWater = highway::And(highway::Gt(area, zero), highway::Gt(waterMass, zero));
                    const auto safeArea = highway::IfThenElse(hasWater, area, one);
                    const auto waterDepth = highway::IfThenElseZero(
                        hasWater, highway::Mul(highway::Div(waterMass, safeArea), inverseWaterDensity));
                    const auto boundaryHeight =
                        highway::Add(highway::LoadU(doubleTag, elevationData + index), waterDepth);
                    highway::StoreU(waterDepth, doubleTag, waterDepthOut + index);
                    highway::StoreU(boundaryHeight, doubleTag, boundaryHeightOut + index);
                    totalAreaAccumulator.accumulate(area);

                    if (committedMoistureData != nullptr) {
                        const auto rawMoisture =
                            highway::PromoteTo(doubleTag, highway::LoadU(floatTag, committedMoistureData + index));
                        const auto validMoistureMask =
                            highway::And(highway::IsFinite(rawMoisture), highway::Gt(rawMoisture, zero));
                        const auto localMoisture = highway::IfThenElseZero(validMoistureMask, rawMoisture);
                        positiveMoistureCount +=
                            static_cast<std::uint32_t>(highway::CountTrue(doubleTag, validMoistureMask));
                        weightedMoistureAccumulator.accumulate(highway::Mul(area, localMoisture));
                    }

                    const auto temperature = highway::LoadU(doubleTag, surfaceTemperatureData + index);
                    auto boilingOrMolten = highway::FirstN(doubleTag, 0U);
                    if (checkMoltenOrSupercritical) {
                        const auto liquidFraction = highway::LoadU(doubleTag, surfaceLiquidFractionData + index);
                        const auto lidThickness = highway::LoadU(doubleTag, lithosphereThicknessData + index);
                        const auto percolatingMelt =
                            highway::And(highway::Gt(liquidFraction, meltPercolationThreshold),
                                         highway::Or(highway::Gt(temperature, accessibleLidTemperature),
                                                     highway::Lt(lidThickness, accessibleLidThickness)));
                        boilingOrMolten =
                            highway::Or(percolatingMelt, highway::Ge(temperature, criticalWaterTemperature));
                    }
                    if (hasBoilingThreshold) {
                        boilingOrMolten =
                            highway::Or(boilingOrMolten, highway::Gt(temperature, boilingThresholdVector));
                    }
                    const auto liquidSubBoiling = highway::AndNot(boilingOrMolten, highway::Gt(waterDepth, zero));
                    liquidAreaAccumulator.accumulate(highway::IfThenElseZero(liquidSubBoiling, area));
                    weightedLiquidTemperatureAccumulator.accumulate(
                        highway::IfThenElseZero(liquidSubBoiling, highway::Mul(area, temperature)));
                    const auto deepOcean =
                        highway::And(liquidSubBoiling, highway::Gt(waterDepth, activeOceanDepthFloor));
                    const auto solidAngle = highway::LoadU(doubleTag, solidAngles + index);
                    oceanSolidAngleAccumulator.accumulate(highway::IfThenElseZero(deepOcean, solidAngle));
                    weightedOceanLevelAccumulator.accumulate(
                        highway::IfThenElseZero(deepOcean, highway::Mul(solidAngle, boundaryHeight)));
                }
                totalAreaAccumulator.flushInto(totalAreaSum);
                liquidAreaAccumulator.flushInto(liquidAreaSum);
                weightedLiquidTemperatureAccumulator.flushInto(weightedLiquidTemperatureSum);
                oceanSolidAngleAccumulator.flushInto(oceanSolidAngleSum);
                weightedOceanLevelAccumulator.flushInto(weightedOceanLevelSum);
                if (committedMoistureData != nullptr) {
                    weightedMoistureAccumulator.flushInto(weightedMoistureSum);
                }
            }
            for (; index < endIndex; ++index) {
                const double area = std::max(cellAreas[index], 0.0);
                const double waterDepth =
                    (area > 0.0 && waterMassData[index] > 0.0) ? (waterMassData[index] / (area * waterDensity)) : 0.0;
                const double boundaryHeight = elevationData[index] + waterDepth;
                waterDepthOut[index] = waterDepth;
                boundaryHeightOut[index] = boundaryHeight;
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

                const double temperature = surfaceTemperatureData[index];
                const bool subBoiling = !columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, index) &&
                                        !(boilingThreshold > 0.0 && temperature > boilingThreshold);
                if (waterDepth > 0.0 && subBoiling) {
                    world::accumulate(liquidAreaSum, area);
                    world::accumulate(weightedLiquidTemperatureSum, area * temperature);
                    if (waterDepth > minimumActiveOceanDepthMeters) {
                        const double solidAngle = solidAngles[index];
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
    double referenceSaturationPressure, double committedMoistureRatio = 0.0,
    double precomputedLatitudeMoistureWeight = 0.0) noexcept {
    if (!allowTerrestrialSnow || waterDepthMeters > 0.0 || molten ||
        surfaceTemperatureKelvin >= columnHydrosphere::cryosphereSnowfallTransitionUpperKelvin ||
        !(referenceOceanPrecipitationRate > 0.0)) {
        return 0.0;
    }
    double moistureAvailabilityWeight = 0.0;
    if (std::isfinite(committedMoistureRatio) && committedMoistureRatio > 0.0) {
        moistureAvailabilityWeight = std::clamp(committedMoistureRatio, terrestrialSnowMoistureModulationMinimumFactor,
                                                terrestrialSnowMoistureModulationMaximumFactor);
    } else if (precomputedLatitudeMoistureWeight > 0.0) {
        moistureAvailabilityWeight = precomputedLatitudeMoistureWeight;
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
