// Cohesive thermal-climate circulation and lateral forcing bridge (274 lines): binds zero-copy wind, ocean, and
// lateral-heat-flux views directly onto StepClimateTransferCache and manages magma-ocean lateral flux refreshes.
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "column-climate/fn/ClearClimateFields.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-climate/schema/LateralClimateHeatTransportInputs.hpp"
#include "column-thermal/fn/EvaluateMagmaOceanLateralHeatTransport.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/ThermalLateralClimateCacheBridge.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::columnThermal::detail {

std::shared_ptr<const std::vector<double>> acquireNormalizedLatitudeInsolationFactors(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<std::vector<double>>(grid, [&]() {
        const std::uint32_t count = grid.totalCellCount;
        auto factors = std::make_shared<std::vector<double>>(count, 1.0);
        world::CompensatedSum weightedSum{};
        world::CompensatedSum solidAngleSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
            const double factor = annualMeanLatitudeInsolationFactor(grid.cellDirections[columnIndex].coordinateY);
            (*factors)[columnIndex] = factor;
            world::accumulate(weightedSum, grid.cellSolidAnglesSteradians[columnIndex] * factor);
            world::accumulate(solidAngleSum, grid.cellSolidAnglesSteradians[columnIndex]);
        }
        const double totalSolidAngle = world::combined(solidAngleSum);
        const double meanFactor = totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 1.0;
        if (meanFactor > 0.0) {
            const double inverseMean = 1.0 / meanFactor;
            for (double& factor : *factors) {
                factor *= inverseMean;
            }
        }
        return factors;
    });
}

void computeNormalizedLatitudeInsolationFactors(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                bool uniformInsolationControl, std::vector<double>& factorsOutput) {
    if (uniformInsolationControl || grid.totalCellCount == 0U) {
        factorsOutput.clear();
        return;
    }
    const auto cachedFactors = acquireNormalizedLatitudeInsolationFactors(grid);
    factorsOutput.assign(cachedFactors->begin(), cachedFactors->end());
}

void populateThermalClimateCirculationFields(const planetColumns::PlanetColumns& columns, double evaluationSeconds,
                                             ThermalEvolutionContext& context, core::WorkQueue* workQueue,
                                             columnClimate::StepClimateTransferCache* stepClimateCache) {
    const std::uint32_t cellCount = columns.columnCount();
    const auto oceanSignature =
        columnClimate::computeActiveOceanMaskSignature(columns, context.currentMeanSurfaceTemperatureKelvin);
    const double currentSurfacePressure = columns.atmosphere.surfacePressurePascals;
    const bool canReuseWind = columnClimate::canReuseCachedSurfaceWind(
        stepClimateCache, columns, oceanSignature, context.currentMeanSurfaceTemperatureKelvin, currentSurfacePressure);

    if (stepClimateCache != nullptr) {
        if (!canReuseWind) {
            columnClimate::evaluateTwoDimensionalSurfaceWindInto(columns, stepClimateCache->surfaceWindField,
                                                                 evaluationSeconds, workQueue, true);
            columnClimate::recordCachedSurfaceWindMetadata(*stepClimateCache, columns, oceanSignature,
                                                           context.currentMeanSurfaceTemperatureKelvin,
                                                           currentSurfacePressure);
        }
        context.activeSurfaceWindField = &stepClimateCache->surfaceWindField;
    } else {
        columnClimate::evaluateTwoDimensionalSurfaceWindInto(columns, context.surfaceWindField, evaluationSeconds,
                                                             workQueue, true);
        context.activeSurfaceWindField = &context.surfaceWindField;
    }

    if (context.totalSpatialSurfaceWaterMassKilograms > 0.0) {
        if (stepClimateCache != nullptr) {
            const bool canReuseOcean =
                canReuseWind && columnClimate::canReuseCachedOceanCirculation(
                                    stepClimateCache, cellCount, oceanSignature,
                                    context.currentMeanSurfaceTemperatureKelvin, currentSurfacePressure);
            if (!canReuseOcean) {
                columnClimate::evaluatePlanetaryOceanCirculationInto(
                    columns, *context.activeSurfaceWindField, stepClimateCache->oceanCirculationField, workQueue);
                columnClimate::recordCachedOceanCirculationMetadata(*stepClimateCache, oceanSignature,
                                                                    context.currentMeanSurfaceTemperatureKelvin,
                                                                    currentSurfacePressure, true);
            }
            context.activeOceanCirculationField = &stepClimateCache->oceanCirculationField;
        } else {
            columnClimate::evaluatePlanetaryOceanCirculationInto(columns, *context.activeSurfaceWindField,
                                                                 context.oceanCirculationField, workQueue);
            context.activeOceanCirculationField = &context.oceanCirculationField;
        }
    } else {
        columnClimate::clearPlanetaryOceanCirculationField(context.oceanCirculationField);
        context.activeOceanCirculationField = &context.oceanCirculationField;
        if (stepClimateCache != nullptr) {
            stepClimateCache->oceanSignature = oceanSignature;
            stepClimateCache->oceanWindGeneration = 0U;
            stepClimateCache->hasOceanCirculationField = false;
        }
    }
    restoreCachedLateralClimateForcingIntoContext(columns, oceanSignature, context, stepClimateCache);
}

void refreshCachedMagmaOceanLateralHeatFlux(const planetColumns::PlanetColumns& columns,
                                            ThermalEvolutionContext& context, double solarConstantWattsPerSquareMeter,
                                            double substepGreenhouseBlanketing, double substepInfraredOpticalDepth,
                                            double substepAtmosphericShortwaveAlbedo,
                                            double substepGlobalEffectiveBondAlbedo,
                                            std::span<const double> latitudeFactors,
                                            std::span<const double> activeSnowCover, core::WorkQueue* workQueue) {
    constexpr double magmaLateralTemperatureDriftThresholdKelvin = 15.0;
    constexpr double magmaLateralLiquidFractionDriftThreshold = 0.02;
    constexpr double magmaLateralRelativeGreenhouseDriftThreshold = 0.02;
    constexpr double magmaLateralRelativeSolarDriftThreshold = 0.005;
    constexpr double magmaLateralBareAlbedoDriftThreshold = 0.005;
    constexpr std::uint32_t magmaLateralMaximumCachedSubsteps = 8U;

    const bool needsRefresh =
        !context.hasCachedMagmaOceanLateralFlux ||
        context.substepsSinceMagmaLateralRefresh >= magmaLateralMaximumCachedSubsteps ||
        std::abs(context.currentMeanSurfaceTemperatureKelvin - context.cachedMagmaLateralMeanTemperatureKelvin) >=
            magmaLateralTemperatureDriftThresholdKelvin ||
        std::abs(context.currentMeanLiquidFraction - context.cachedMagmaLateralMeanLiquidFraction) >=
            magmaLateralLiquidFractionDriftThreshold ||
        std::abs(substepGreenhouseBlanketing - context.cachedMagmaLateralGreenhouseFactor) >=
            magmaLateralRelativeGreenhouseDriftThreshold * std::max(context.cachedMagmaLateralGreenhouseFactor, 1.0) ||
        std::abs(solarConstantWattsPerSquareMeter - context.cachedMagmaLateralSolarConstantWattsPerSquareMeter) >=
            magmaLateralRelativeSolarDriftThreshold *
                std::max(context.cachedMagmaLateralSolarConstantWattsPerSquareMeter, 1.0) ||
        std::abs(context.meanBareBondAlbedo - context.cachedMagmaLateralBareBondAlbedo) >=
            magmaLateralBareAlbedoDriftThreshold;
    if (!needsRefresh) {
        ++context.substepsSinceMagmaLateralRefresh;
        return;
    }

    evaluateMagmaOceanLateralHeatFlux(
        columns, context.atmosphereActive, context.mantleDepthMeters, solarConstantWattsPerSquareMeter,
        substepGreenhouseBlanketing, substepInfraredOpticalDepth, substepAtmosphericShortwaveAlbedo,
        context.meanBareBondAlbedo, substepGlobalEffectiveBondAlbedo, latitudeFactors, activeSnowCover,
        context.magmaOceanAbsorbedSolarFluxScratch, context.magmaOceanRedistributionEfficiencyScratch,
        context.magmaOceanLateralHeatFluxWattsPerSquareMeter, workQueue);
    context.hasCachedMagmaOceanLateralFlux = true;
    context.cachedMagmaLateralMeanTemperatureKelvin = context.currentMeanSurfaceTemperatureKelvin;
    context.cachedMagmaLateralMeanLiquidFraction = context.currentMeanLiquidFraction;
    context.cachedMagmaLateralGreenhouseFactor = substepGreenhouseBlanketing;
    context.cachedMagmaLateralSolarConstantWattsPerSquareMeter = solarConstantWattsPerSquareMeter;
    context.cachedMagmaLateralBareBondAlbedo = context.meanBareBondAlbedo;
    context.substepsSinceMagmaLateralRefresh = 0U;
}

const columnClimate::LateralClimateThermalForcing* refreshCachedLateralClimateForcing(
    const planetColumns::PlanetColumns& columns, ThermalEvolutionContext& context,
    double solarConstantWattsPerSquareMeter, double substepGreenhouseBlanketing, double substepInfraredOpticalDepth,
    double substepAtmosphericShortwaveAlbedo, double substepGlobalEffectiveBondAlbedo, double substepDurationSeconds,
    std::span<const double> latitudeFactors, std::span<const double> terrestrialSnowCoverFraction,
    bool hasPrecomputedSurfaceScan, core::WorkQueue* workQueue,
    columnClimate::StepClimateTransferCache* stepClimateCache) {
    const std::uint32_t count = columns.columnCount();
    const bool steamTransientRegime =
        context.currentMeanSurfaceTemperatureKelvin > postSolidificationSteamResolutionTemperatureKelvin;
    const bool snowFreeWarmRegime = context.currentMinimumSurfaceTemperatureKelvin > 300.0;
    const bool hasAnyCurrentSnowCover = std::any_of(
        terrestrialSnowCoverFraction.begin(), terrestrialSnowCoverFraction.end(), [](double snowFraction) noexcept {
            return snowFraction > 0.0;
        });
    const bool snowFreeRegime =
        snowFreeWarmRegime || (!context.cachedLateralHasAnySnowCover && !hasAnyCurrentSnowCover);
    const double temperatureRefreshThresholdKelvin = steamTransientRegime
                                                         ? (snowFreeWarmRegime ? 15.0 : 2.0)
                                                         : (snowFreeWarmRegime ? 4.0 : (snowFreeRegime ? 2.0 : 0.5));
    const double relativeRefreshThreshold =
        steamTransientRegime ? (snowFreeWarmRegime ? 0.05 : 0.02) : (snowFreeRegime ? 0.015 : 0.005);
    const double albedoRefreshThreshold =
        steamTransientRegime ? (snowFreeWarmRegime ? 0.02 : 0.008) : (snowFreeRegime ? 0.006 : 0.002);
    const columnClimate::LateralClimateThermalForcing* currentLateralForcing =
        context.activeLateralForcing != nullptr ? context.activeLateralForcing : &context.cachedLateralForcing;
    bool anyLocalSnowCoverShifted = false;
    if (context.hasCachedLateralForcing && terrestrialSnowCoverFraction.size() == count &&
        currentLateralForcing->terrestrialSnowCoverFraction.size() == count) {
        constexpr double localSnowRefreshThreshold = 0.12;
        const double* cachedSnow = currentLateralForcing->terrestrialSnowCoverFraction.data();
        for (std::uint32_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
            if (std::abs(terrestrialSnowCoverFraction[cellIndex] - cachedSnow[cellIndex]) >=
                localSnowRefreshThreshold) {
                anyLocalSnowCoverShifted = true;
                break;
            }
        }
    }
    const bool staleSnowOnWarmSurface = context.hasCachedLateralForcing && context.cachedLateralHasAnySnowCover &&
                                        (terrestrialSnowCoverFraction.empty() || snowFreeWarmRegime);
    const bool substepDurationShifted =
        context.hasCachedLateralForcing &&
        std::abs(substepDurationSeconds - context.cachedLateralSubstepDurationSeconds) >=
            0.25 * std::max(context.cachedLateralSubstepDurationSeconds, 1.0);
    const bool needsLateralRefresh =
        !context.hasCachedLateralForcing || anyLocalSnowCoverShifted || staleSnowOnWarmSurface ||
        substepDurationShifted || context.substepsSinceLateralForcingRefresh >= 10U ||
        std::abs(context.currentMeanSurfaceTemperatureKelvin - context.cachedLateralMeanTemperatureKelvin) >=
            temperatureRefreshThresholdKelvin ||
        std::abs(substepGreenhouseBlanketing - context.cachedLateralGreenhouseFactor) >=
            relativeRefreshThreshold * std::max(context.cachedLateralGreenhouseFactor, 1.0) ||
        std::abs(solarConstantWattsPerSquareMeter - context.cachedLateralSolarConstantWattsPerSquareMeter) >=
            relativeRefreshThreshold * std::max(context.cachedLateralSolarConstantWattsPerSquareMeter, 1.0) ||
        std::abs(context.meanBareBondAlbedo - context.cachedLateralBareBondAlbedo) >= albedoRefreshThreshold;
    if (needsLateralRefresh) {
        const columnClimate::LateralClimateHeatTransportInputs heatInputs{
            .solarConstantWattsPerSquareMeter = solarConstantWattsPerSquareMeter,
            .baseGreenhouseBlanketingFactor = substepGreenhouseBlanketing,
            .atmosphericInfraredOpticalDepth = substepInfraredOpticalDepth,
            .atmosphericShortwaveAlbedo = substepAtmosphericShortwaveAlbedo,
            .meanBareBondAlbedo = context.meanBareBondAlbedo,
            .globalEffectiveBondAlbedo = substepGlobalEffectiveBondAlbedo,
            .meanSurfaceTemperatureKelvin = context.currentMeanSurfaceTemperatureKelvin,
            .totalSpatialSurfaceWaterMassKilograms = context.totalSpatialSurfaceWaterMassKilograms,
            .latitudeInsolationFactors = latitudeFactors,
            .precomputedTerrestrialSnowCoverFraction = terrestrialSnowCoverFraction,
            .precomputedSurfaceScan = hasPrecomputedSurfaceScan ? &context.surfaceScan : nullptr,
            .thermalSubstepDurationSeconds = substepDurationSeconds,
            .atmosphereActive = context.atmosphereActive,
        };
        const columnClimate::TwoDimensionalSurfaceWindField& activeWindField =
            context.activeSurfaceWindField != nullptr ? *context.activeSurfaceWindField : context.surfaceWindField;
        const columnClimate::PlanetaryOceanCirculationField& activeOceanField =
            context.activeOceanCirculationField != nullptr ? *context.activeOceanCirculationField
                                                           : context.oceanCirculationField;
        const bool writeDirectlyIntoStepCache =
            (stepClimateCache != nullptr) && (stepClimateCache->windGeneration > 0U);
        columnClimate::LateralClimateThermalForcing& targetLateralForcing =
            writeDirectlyIntoStepCache ? stepClimateCache->lateralClimateForcing : context.cachedLateralForcing;
        columnClimate::evaluateLateralClimateHeatTransportInto(columns, activeWindField, activeOceanField, heatInputs,
                                                               targetLateralForcing, workQueue,
                                                               &context.lateralClimateWorkspace);
        context.activeLateralForcing = &targetLateralForcing;
        context.hasCachedLateralForcing = true;
        context.cachedLateralHasAnySnowCover =
            std::any_of(targetLateralForcing.terrestrialSnowCoverFraction.begin(),
                        targetLateralForcing.terrestrialSnowCoverFraction.end(), [](double snowFraction) noexcept {
                            return snowFraction > 0.0;
                        });
        context.cachedLateralMeanTemperatureKelvin = context.currentMeanSurfaceTemperatureKelvin;
        context.cachedLateralGreenhouseFactor = substepGreenhouseBlanketing;
        context.cachedLateralSolarConstantWattsPerSquareMeter = solarConstantWattsPerSquareMeter;
        context.cachedLateralBareBondAlbedo = context.meanBareBondAlbedo;
        context.cachedLateralSubstepDurationSeconds = substepDurationSeconds;
        context.substepsSinceLateralForcingRefresh = 0U;
        if (writeDirectlyIntoStepCache) {
            persistCachedLateralClimateForcingMetadataToStepCache(columns, context, stepClimateCache);
        }
    } else {
        ++context.substepsSinceLateralForcingRefresh;
        if (stepClimateCache != nullptr && stepClimateCache->hasLateralClimateForcing) {
            stepClimateCache->lateralClimateSubstepsSinceRefresh = context.substepsSinceLateralForcingRefresh;
        }
    }
    return context.activeLateralForcing != nullptr ? context.activeLateralForcing : &context.cachedLateralForcing;
}

} // namespace derivean::simulation::columnThermal::detail
