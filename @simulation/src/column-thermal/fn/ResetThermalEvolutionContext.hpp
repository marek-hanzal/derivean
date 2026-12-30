#pragma once

#include "column-climate/fn/ClearClimateFields.hpp"
#include "column-thermal/schema/ThermalEvolutionContext.hpp"

namespace derivean::simulation::columnThermal::detail {

// Resets every scalar, flag, and warm-start size on a reusable thread_local ThermalEvolutionContext while preserving
// all allocated vector capacities. Explicitly clears lateralClimateWorkspace.warmStartPotentialTemperatureKelvin size
// to 0 so full-precision double warm starts never bleed across steps or runs (0-ULP bit-identical).
inline void resetThermalEvolutionContextForCall(ThermalEvolutionContext& context) noexcept {
    context.atmosphereActive = false;
    context.totalSolidAngle = 1.0e-12;
    context.totalMantleMassKilograms = 0.0;
    context.totalBasaltMassKilograms = 0.0;
    context.totalFelsicMassKilograms = 0.0;
    context.totalSpatialSurfaceWaterMassKilograms = 0.0;
    context.meanBareBondAlbedo = 0.0;
    context.currentMeanSurfaceTemperatureKelvin = 0.0;
    context.currentMinimumSurfaceTemperatureKelvin = 0.0;
    context.currentMeanLiquidFraction = 0.0;
    context.initialGreenhouseBlanketingFactor = 1.0;
    context.hasAnyMoltenSurfaceColumn = false;
    context.hasActiveFluidLidMelt = false;
    context.needsThinLidResolution = false;
    context.hasHotAtmosphericMagmaSkin = false;
    context.needsCirculationContrastRefresh = false;
    context.coreAreaSquareMeters = 0.0;
    context.coreBoundaryLayerThicknessMeters = 0.0;
    context.mantleDepthMeters = 0.0;
    context.coreHeatCapacityJoulesPerKelvin = 0.0;

    columnClimate::clearTwoDimensionalSurfaceWindField(context.surfaceWindField);
    columnClimate::clearPlanetaryOceanCirculationField(context.oceanCirculationField);
    columnClimate::clearLateralClimateSurfaceScan(context.surfaceScan);
    context.lateralClimateWorkspace.warmStartPotentialTemperatureKelvin.clear();
    columnClimate::clearLateralClimateThermalForcing(context.cachedLateralForcing);
    context.activeSurfaceWindField = &context.surfaceWindField;
    context.activeOceanCirculationField = &context.oceanCirculationField;
    context.activeLateralForcing = &context.cachedLateralForcing;

    context.hasCachedLateralForcing = false;
    context.cachedLateralHasAnySnowCover = false;
    context.cachedLateralMeanTemperatureKelvin = 0.0;
    context.cachedLateralGreenhouseFactor = 1.0;
    context.cachedLateralSolarConstantWattsPerSquareMeter = 0.0;
    context.cachedLateralBareBondAlbedo = 0.0;
    context.cachedLateralSubstepDurationSeconds = 0.0;
    context.substepsSinceLateralForcingRefresh = 0U;

    context.magmaOceanAbsorbedSolarFluxScratch.clear();
    context.magmaOceanRedistributionEfficiencyScratch.clear();
    context.magmaOceanLateralHeatFluxWattsPerSquareMeter.clear();
    context.hasCachedMagmaOceanLateralFlux = false;
    context.cachedMagmaLateralMeanTemperatureKelvin = 0.0;
    context.cachedMagmaLateralMeanLiquidFraction = 0.0;
    context.cachedMagmaLateralGreenhouseFactor = 1.0;
    context.cachedMagmaLateralSolarConstantWattsPerSquareMeter = 0.0;
    context.cachedMagmaLateralBareBondAlbedo = 0.0;
    context.substepsSinceMagmaLateralRefresh = 0U;
}

} // namespace derivean::simulation::columnThermal::detail
