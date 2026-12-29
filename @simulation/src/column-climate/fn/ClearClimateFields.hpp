#pragma once

#include "column-climate/schema/LateralClimateSurfaceScan.hpp"
#include "column-climate/schema/LateralClimateThermalForcing.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"

namespace derivean::simulation::columnClimate {

inline void clearTwoDimensionalSurfaceWindField(TwoDimensionalSurfaceWindField& field) noexcept {
    field.meanSurfaceTemperatureKelvin = 0.0;
    field.referenceLandWindSpeedMetersPerSecond = 0.0;
    field.referenceOceanWindSpeedMetersPerSecond = 0.0;
    field.surfaceAirDensityKilogramsPerCubicMeter = 0.0;
    field.windEastMetersPerSecond.clear();
    field.windNorthMetersPerSecond.clear();
    field.windSpeedTenMetersPerSecond.clear();
    field.atmosphericStreamfunctionSquareMetersPerSecond.clear();
    field.atmosphericEdgeFluxCubicMetersPerSecond.clear();
    field.seaLevelReducedTemperatureKelvin.clear();
}

inline void clearPlanetaryOceanCirculationField(PlanetaryOceanCirculationField& field) noexcept {
    field.activeOceanMask.clear();
    field.barotropicStreamfunctionCubicMetersPerSecond.clear();
    field.edgeVolumeFluxCubicMetersPerSecond.clear();
    field.oceanVelocityEastMetersPerSecond.clear();
    field.oceanVelocityNorthMetersPerSecond.clear();
    field.ekmanUpwellingVelocityMetersPerSecond.clear();
    field.oceanHeatConvergenceWattsPerSquareMeter.clear();
    field.peakGyreTransportSverdrups = 0.0;
    field.hasActiveOceanCirculation = false;
}

inline void clearLateralClimateSurfaceScan(LateralClimateSurfaceScan& scan) noexcept {
    scan.waterDepthMeters.clear();
    scan.surfaceBoundaryHeightMeters.clear();
    scan.seaLevelReferenceMeters = 0.0;
    scan.surfaceLiquidWaterAreaFraction = 0.0;
    scan.meanLiquidWaterTemperatureKelvin = 288.0;
    scan.boilingThresholdKelvin = 0.0;
    scan.hasCondensedSurfaceWater = false;
}

inline void clearLateralClimateThermalForcing(LateralClimateThermalForcing& forcing) noexcept {
    forcing.lateralHeatFluxWattsPerSquareMeter.clear();
    forcing.localGreenhouseFactor.clear();
    forcing.elevationLapseCoolingKelvin.clear();
    forcing.terrestrialSnowCoverFraction.clear();
    forcing.oceanBasalHeatFluxWattsPerSquareMeter.clear();
    forcing.edgeHeatFluxCheckResidualWatts = 0.0;
}

inline void resetStepClimateTransferCache(StepClimateTransferCache& cache) noexcept {
    clearTwoDimensionalSurfaceWindField(cache.surfaceWindField);
    clearPlanetaryOceanCirculationField(cache.oceanCirculationField);
    clearLateralClimateThermalForcing(cache.lateralClimateForcing);
    cache.normalizedPrecipitationWeights.clear();
    cache.precipitationSubBoilingMask.clear();
    cache.windElevationMeters.clear();
    cache.windVegetationCarbonMassKilograms.clear();
    cache.windOceanSignature = ActiveOceanMaskSignature{};
    cache.oceanSignature = ActiveOceanMaskSignature{};
    cache.lateralClimateOceanSignature = ActiveOceanMaskSignature{};
    cache.windMeanSurfaceTemperatureKelvin = 0.0;
    cache.windSurfacePressurePascals = 0.0;
    cache.oceanMeanSurfaceTemperatureKelvin = 0.0;
    cache.oceanSurfacePressurePascals = 0.0;
    cache.lateralClimateMeanSurfaceTemperatureKelvin = 0.0;
    cache.lateralClimateGreenhouseFactor = 1.0;
    cache.lateralClimateSolarConstantWattsPerSquareMeter = 0.0;
    cache.lateralClimateBareBondAlbedo = 0.0;
    cache.lateralClimateSubstepDurationSeconds = 0.0;
    cache.lateralClimateSurfacePressurePascals = 0.0;
    cache.lateralClimateTotalSurfaceWaterMassKilograms = 0.0;
    cache.windGeneration = 0U;
    cache.oceanWindGeneration = 0U;
    cache.lateralClimateWindGeneration = 0U;
    cache.lateralClimateSubstepsSinceRefresh = 0U;
    cache.precipitationSubBoilingCellCount = 0U;
    cache.precipitationSubBoilingMaskHash = 0U;
    cache.windBiosphereEnabled = false;
    cache.hasSurfaceWindField = false;
    cache.hasOceanCirculationField = false;
    cache.lateralClimateHasOceanCirculation = false;
    cache.lateralClimateHasAnySnowCover = false;
    cache.lateralClimateAtmosphereActive = false;
    cache.lateralClimateUniformInsolation = false;
    cache.lateralClimateHasAnyMoltenSurfaceColumn = false;
    cache.hasLateralClimateForcing = false;
    cache.hasNormalizedPrecipitationWeights = false;
}

} // namespace derivean::simulation::columnClimate
