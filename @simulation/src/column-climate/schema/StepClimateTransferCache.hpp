#pragma once

#include "column-climate/schema/ActiveOceanMaskSignature.hpp"
#include "column-climate/schema/LateralClimateThermalForcing.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate {

// Ephemeral stack-scoped intra-step cache shared across Thermal Half #1, Hydrosphere #1, Coastal Wave Abrasion,
// Thermal Half #2, and Post-Flexure Hydrosphere #2 within one coupled substep of advancePlanetColumns. Holds zero
// cross-step state so replay, pause/restore, and 1T == NT stay strictly bitwise deterministic.
struct StepClimateTransferCache {
    TwoDimensionalSurfaceWindField surfaceWindField{};
    PlanetaryOceanCirculationField oceanCirculationField{};
    LateralClimateThermalForcing lateralClimateForcing{};
    std::vector<double> normalizedPrecipitationWeights{};
    std::vector<std::uint8_t> precipitationSubBoilingMask{};
    std::vector<double> windElevationMeters{};
    std::vector<double> windVegetationCarbonMassKilograms{};
    ActiveOceanMaskSignature windOceanSignature{};
    ActiveOceanMaskSignature oceanSignature{};
    ActiveOceanMaskSignature lateralClimateOceanSignature{};
    double windMeanSurfaceTemperatureKelvin = 0.0;
    double windSurfacePressurePascals = 0.0;
    double oceanMeanSurfaceTemperatureKelvin = 0.0;
    double oceanSurfacePressurePascals = 0.0;
    double lateralClimateMeanSurfaceTemperatureKelvin = 0.0;
    double lateralClimateGreenhouseFactor = 1.0;
    double lateralClimateSolarConstantWattsPerSquareMeter = 0.0;
    double lateralClimateBareBondAlbedo = 0.0;
    double lateralClimateSubstepDurationSeconds = 0.0;
    double lateralClimateSurfacePressurePascals = 0.0;
    double lateralClimateTotalSurfaceWaterMassKilograms = 0.0;
    std::uint64_t windGeneration = 0U;
    std::uint64_t oceanWindGeneration = 0U;
    std::uint64_t lateralClimateWindGeneration = 0U;
    std::uint32_t lateralClimateSubstepsSinceRefresh = 0U;
    std::uint32_t precipitationSubBoilingCellCount = 0U;
    std::uint64_t precipitationSubBoilingMaskHash = 0U;
    bool windBiosphereEnabled = false;
    bool hasSurfaceWindField = false;
    bool hasOceanCirculationField = false;
    bool lateralClimateHasOceanCirculation = false;
    bool lateralClimateHasAnySnowCover = false;
    bool lateralClimateAtmosphereActive = false;
    bool lateralClimateUniformInsolation = false;
    bool lateralClimateHasAnyMoltenSurfaceColumn = false;
    bool hasLateralClimateForcing = false;
    bool hasNormalizedPrecipitationWeights = false;
};

} // namespace derivean::simulation::columnClimate
