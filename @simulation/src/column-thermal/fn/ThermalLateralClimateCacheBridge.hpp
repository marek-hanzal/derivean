#pragma once

#include "column-climate/fn/StepLateralClimateCacheHelpers.hpp"
#include "column-climate/schema/ActiveOceanMaskSignature.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-thermal/schema/ThermalEvolutionContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::simulation::columnThermal::detail {

inline void restoreCachedLateralClimateForcingIntoContext(
    const planetColumns::PlanetColumns& columns, const columnClimate::ActiveOceanMaskSignature& oceanSignature,
    ThermalEvolutionContext& context, const columnClimate::StepClimateTransferCache* stepClimateCache) noexcept {
    if (context.needsCirculationContrastRefresh) {
        return;
    }
    const bool hasOceanCirculation = (context.activeOceanCirculationField != nullptr) &&
                                     context.activeOceanCirculationField->hasActiveOceanCirculation;
    if (!columnClimate::canReuseCachedLateralClimateForcing(
            stepClimateCache, columns, context.atmosphereActive, context.hasAnyMoltenSurfaceColumn, hasOceanCirculation,
            oceanSignature, columns.atmosphere.surfacePressurePascals, context.totalSpatialSurfaceWaterMassKilograms)) {
        return;
    }
    // Zero-copy view directly onto stepClimateCache->lateralClimateForcing (saves ~1 MB memcpy per thermal call).
    context.activeLateralForcing = &stepClimateCache->lateralClimateForcing;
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

inline void persistCachedLateralClimateForcingMetadataToStepCache(
    const planetColumns::PlanetColumns& columns, const ThermalEvolutionContext& context,
    columnClimate::StepClimateTransferCache* stepClimateCache) noexcept {
    if (stepClimateCache == nullptr || !context.hasCachedLateralForcing) {
        return;
    }
    const bool hasOceanCirculation = (context.activeOceanCirculationField != nullptr) &&
                                     context.activeOceanCirculationField->hasActiveOceanCirculation;
    const columnClimate::ActiveOceanMaskSignature& oceanSignature =
        hasOceanCirculation ? stepClimateCache->oceanSignature : stepClimateCache->windOceanSignature;
    columnClimate::recordCachedLateralClimateForcingMetadata(
        *stepClimateCache, columns, context.atmosphereActive, context.hasAnyMoltenSurfaceColumn, hasOceanCirculation,
        oceanSignature, context.cachedLateralMeanTemperatureKelvin, context.cachedLateralGreenhouseFactor,
        context.cachedLateralSolarConstantWattsPerSquareMeter, context.cachedLateralBareBondAlbedo,
        context.cachedLateralSubstepDurationSeconds, columns.atmosphere.surfacePressurePascals,
        context.totalSpatialSurfaceWaterMassKilograms, context.cachedLateralHasAnySnowCover,
        context.substepsSinceLateralForcingRefresh);
}

} // namespace derivean::simulation::columnThermal::detail
