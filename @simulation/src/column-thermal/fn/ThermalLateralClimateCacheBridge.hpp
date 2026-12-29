#pragma once

#include "column-climate/fn/StepLateralClimateCacheHelpers.hpp"
#include "column-climate/schema/ActiveOceanMaskSignature.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-thermal/schema/ThermalEvolutionContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::simulation::columnThermal::detail {

inline void restoreCachedLateralClimateForcingIntoContext(
    const planetColumns::PlanetColumns& columns, const columnClimate::ActiveOceanMaskSignature& oceanSignature,
    ThermalEvolutionContext& context, const columnClimate::StepClimateTransferCache* stepClimateCache) {
    if (context.needsCirculationContrastRefresh) {
        return;
    }
    if (!columnClimate::canReuseCachedLateralClimateForcing(
            stepClimateCache, columns, context.atmosphereActive, context.hasAnyMoltenSurfaceColumn,
            context.oceanCirculationField.hasActiveOceanCirculation, oceanSignature,
            columns.atmosphere.surfacePressurePascals, context.totalSpatialSurfaceWaterMassKilograms)) {
        return;
    }
    context.cachedLateralForcing = stepClimateCache->lateralClimateForcing;
    context.hasCachedLateralForcing = true;
    context.cachedLateralHasAnySnowCover = stepClimateCache->lateralClimateHasAnySnowCover;
    context.cachedLateralMeanTemperatureKelvin = stepClimateCache->lateralClimateMeanSurfaceTemperatureKelvin;
    context.cachedLateralGreenhouseFactor = stepClimateCache->lateralClimateGreenhouseFactor;
    context.cachedLateralSolarConstantWattsPerSquareMeter =
        stepClimateCache->lateralClimateSolarConstantWattsPerSquareMeter;
    context.cachedLateralBareBondAlbedo = stepClimateCache->lateralClimateBareBondAlbedo;
    context.cachedLateralSubstepDurationSeconds = stepClimateCache->lateralClimateSubstepDurationSeconds;
    context.substepsSinceLateralForcingRefresh = stepClimateCache->lateralClimateSubstepsSinceRefresh;
}

inline void persistCachedLateralClimateForcingToStepCache(const planetColumns::PlanetColumns& columns,
                                                          const ThermalEvolutionContext& context,
                                                          columnClimate::StepClimateTransferCache* stepClimateCache) {
    if (stepClimateCache == nullptr || !context.hasCachedLateralForcing) {
        return;
    }
    const columnClimate::ActiveOceanMaskSignature& oceanSignature =
        context.oceanCirculationField.hasActiveOceanCirculation ? stepClimateCache->oceanSignature
                                                                : stepClimateCache->windOceanSignature;
    columnClimate::recordCachedLateralClimateForcing(
        *stepClimateCache, columns, context.cachedLateralForcing, context.atmosphereActive,
        context.hasAnyMoltenSurfaceColumn, context.oceanCirculationField.hasActiveOceanCirculation, oceanSignature,
        context.cachedLateralMeanTemperatureKelvin, context.cachedLateralGreenhouseFactor,
        context.cachedLateralSolarConstantWattsPerSquareMeter, context.cachedLateralBareBondAlbedo,
        context.cachedLateralSubstepDurationSeconds, columns.atmosphere.surfacePressurePascals,
        context.totalSpatialSurfaceWaterMassKilograms, context.cachedLateralHasAnySnowCover,
        context.substepsSinceLateralForcingRefresh);
}

} // namespace derivean::simulation::columnThermal::detail
