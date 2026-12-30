#pragma once

#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-climate/schema/ActiveOceanMaskSignature.hpp"
#include "column-climate/schema/LateralClimateThermalForcing.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnClimate {

inline constexpr double stepClimateCacheRelativeSurfaceWaterTolerance = 0.05;

[[nodiscard]] inline bool canReuseCachedLateralClimateForcing(const StepClimateTransferCache* stepClimateCache,
                                                              const planetColumns::PlanetColumns& columns,
                                                              bool atmosphereActive, bool hasAnyMoltenSurfaceColumn,
                                                              bool hasOceanCirculation,
                                                              const ActiveOceanMaskSignature& oceanSignature,
                                                              double currentSurfacePressurePascals,
                                                              double totalSpatialSurfaceWaterMassKilograms) noexcept {
    if (stepClimateCache == nullptr || !columns.grid || !stepClimateCache->hasLateralClimateForcing ||
        stepClimateCache->windGeneration == 0U ||
        stepClimateCache->lateralClimateWindGeneration != stepClimateCache->windGeneration) {
        return false;
    }
    const std::uint32_t cellCount = columns.columnCount();
    if (stepClimateCache->lateralClimateForcing.lateralHeatFluxWattsPerSquareMeter.size() != cellCount ||
        stepClimateCache->lateralClimateForcing.localGreenhouseFactor.size() != cellCount ||
        stepClimateCache->lateralClimateForcing.terrestrialSnowCoverFraction.size() != cellCount) {
        return false;
    }
    if (stepClimateCache->lateralClimateAtmosphereActive != atmosphereActive ||
        stepClimateCache->lateralClimateUniformInsolation != columns.parameters.uniformInsolationControl ||
        stepClimateCache->lateralClimateHasOceanCirculation != hasOceanCirculation ||
        stepClimateCache->lateralClimateHasAnyMoltenSurfaceColumn != hasAnyMoltenSurfaceColumn) {
        return false;
    }
    if (hasOceanCirculation &&
        !isOceanExtentWithinTolerance(oceanSignature, stepClimateCache->lateralClimateOceanSignature, cellCount)) {
        return false;
    }
    if (!isStepClimatePressureWithinTolerance(currentSurfacePressurePascals,
                                              stepClimateCache->lateralClimateSurfacePressurePascals)) {
        return false;
    }
    const double cachedWaterMass = stepClimateCache->lateralClimateTotalSurfaceWaterMassKilograms;
    if ((totalSpatialSurfaceWaterMassKilograms > 0.0) != (cachedWaterMass > 0.0)) {
        return false;
    }
    const double waterScale = std::max({totalSpatialSurfaceWaterMassKilograms, cachedWaterMass, 1.0});
    if (std::abs(totalSpatialSurfaceWaterMassKilograms - cachedWaterMass) >
        stepClimateCacheRelativeSurfaceWaterTolerance * waterScale) {
        return false;
    }
    return true;
}

inline void recordCachedLateralClimateForcingMetadata(
    StepClimateTransferCache& stepClimateCache, const planetColumns::PlanetColumns& columns, bool atmosphereActive,
    bool hasAnyMoltenSurfaceColumn, bool hasOceanCirculation, const ActiveOceanMaskSignature& oceanSignature,
    double meanSurfaceTemperatureKelvin, double greenhouseFactor, double solarConstantWattsPerSquareMeter,
    double bareBondAlbedo, double substepDurationSeconds, double surfacePressurePascals,
    double totalSpatialSurfaceWaterMassKilograms, bool hasAnySnowCover, std::uint32_t substepsSinceRefresh) noexcept {
    if (stepClimateCache.windGeneration == 0U) {
        return;
    }
    stepClimateCache.lateralClimateOceanSignature = oceanSignature;
    stepClimateCache.lateralClimateMeanSurfaceTemperatureKelvin = meanSurfaceTemperatureKelvin;
    stepClimateCache.lateralClimateGreenhouseFactor = greenhouseFactor;
    stepClimateCache.lateralClimateSolarConstantWattsPerSquareMeter = solarConstantWattsPerSquareMeter;
    stepClimateCache.lateralClimateBareBondAlbedo = bareBondAlbedo;
    stepClimateCache.lateralClimateSubstepDurationSeconds = substepDurationSeconds;
    stepClimateCache.lateralClimateSurfacePressurePascals = surfacePressurePascals;
    stepClimateCache.lateralClimateTotalSurfaceWaterMassKilograms = totalSpatialSurfaceWaterMassKilograms;
    stepClimateCache.lateralClimateWindGeneration = stepClimateCache.windGeneration;
    stepClimateCache.lateralClimateSubstepsSinceRefresh = substepsSinceRefresh;
    stepClimateCache.lateralClimateHasOceanCirculation = hasOceanCirculation;
    stepClimateCache.lateralClimateHasAnySnowCover = hasAnySnowCover;
    stepClimateCache.lateralClimateAtmosphereActive = atmosphereActive;
    stepClimateCache.lateralClimateUniformInsolation = columns.parameters.uniformInsolationControl;
    stepClimateCache.lateralClimateHasAnyMoltenSurfaceColumn = hasAnyMoltenSurfaceColumn;
    stepClimateCache.hasLateralClimateForcing = true;
}

inline void recordCachedLateralClimateForcing(
    StepClimateTransferCache& stepClimateCache, const planetColumns::PlanetColumns& columns,
    const LateralClimateThermalForcing& forcing, bool atmosphereActive, bool hasAnyMoltenSurfaceColumn,
    bool hasOceanCirculation, const ActiveOceanMaskSignature& oceanSignature, double meanSurfaceTemperatureKelvin,
    double greenhouseFactor, double solarConstantWattsPerSquareMeter, double bareBondAlbedo,
    double substepDurationSeconds, double surfacePressurePascals, double totalSpatialSurfaceWaterMassKilograms,
    bool hasAnySnowCover, std::uint32_t substepsSinceRefresh) {
    if (stepClimateCache.windGeneration == 0U) {
        return;
    }
    stepClimateCache.lateralClimateForcing = forcing;
    recordCachedLateralClimateForcingMetadata(
        stepClimateCache, columns, atmosphereActive, hasAnyMoltenSurfaceColumn, hasOceanCirculation, oceanSignature,
        meanSurfaceTemperatureKelvin, greenhouseFactor, solarConstantWattsPerSquareMeter, bareBondAlbedo,
        substepDurationSeconds, surfacePressurePascals, totalSpatialSurfaceWaterMassKilograms, hasAnySnowCover,
        substepsSinceRefresh);
}

} // namespace derivean::simulation::columnClimate
