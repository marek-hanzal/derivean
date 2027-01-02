#pragma once

#include "column-climate/schema/LateralClimateHeatTransportWorkspace.hpp"
#include "column-climate/schema/LateralClimateSurfaceScan.hpp"
#include "column-climate/schema/LateralClimateThermalForcing.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnThermal {

// Global radiative, geometric, circulation, and substep-regime state shared across thermal evolution substeps.
struct ThermalEvolutionContext {
    bool atmosphereActive = false;
    double totalSolidAngle = 1.0e-12;
    double totalMantleMassKilograms = 0.0;
    double totalBasaltMassKilograms = 0.0;
    double totalFelsicMassKilograms = 0.0;
    double totalSpatialSurfaceWaterMassKilograms = 0.0;
    double meanBareBondAlbedo = 0.0;
    double currentMeanSurfaceTemperatureKelvin = 0.0;
    double currentMinimumSurfaceTemperatureKelvin = 0.0;
    double currentMeanLiquidFraction = 0.0;
    double initialGreenhouseBlanketingFactor = 1.0;
    bool hasAnyMoltenSurfaceColumn = false;
    bool hasActiveFluidLidMelt = false;
    bool needsThinLidResolution = false;
    bool hasHotAtmosphericMagmaSkin = false;
    bool needsCirculationContrastRefresh = false;
    double coreAreaSquareMeters = 0.0;
    double coreBoundaryLayerThicknessMeters = 0.0;
    double mantleDepthMeters = 0.0;
    double lowerMantleAdiabatMultiplier = 1.0;
    double basaltTurbulentConvectiveBasePrefactor = 0.0;
    double mantleTurbulentConvectiveBasePrefactor = 0.0;
    double coreHeatCapacityJoulesPerKelvin = 0.0;
    columnClimate::TwoDimensionalSurfaceWindField surfaceWindField{};
    columnClimate::PlanetaryOceanCirculationField oceanCirculationField{};
    columnClimate::LateralClimateSurfaceScan surfaceScan{};
    columnClimate::LateralClimateHeatTransportWorkspace lateralClimateWorkspace{};
    columnClimate::LateralClimateThermalForcing cachedLateralForcing{};
    // Non-owning active views bound directly to StepClimateTransferCache when available to eliminate ~5.6 MB/substep
    // deep copies between context and stepClimateCache; default to the local context fields above.
    const columnClimate::TwoDimensionalSurfaceWindField* activeSurfaceWindField = nullptr;
    const columnClimate::PlanetaryOceanCirculationField* activeOceanCirculationField = nullptr;
    const columnClimate::LateralClimateThermalForcing* activeLateralForcing = nullptr;
    bool hasCachedLateralForcing = false;
    bool cachedLateralHasAnySnowCover = false;
    double cachedLateralMeanTemperatureKelvin = 0.0;
    double cachedLateralGreenhouseFactor = 1.0;
    double cachedLateralSolarConstantWattsPerSquareMeter = 0.0;
    double cachedLateralBareBondAlbedo = 0.0;
    double cachedLateralSubstepDurationSeconds = 0.0;
    std::uint32_t substepsSinceLateralForcingRefresh = 0U;
    std::vector<double> magmaOceanAbsorbedSolarFluxScratch{};
    std::vector<double> magmaOceanRedistributionEfficiencyScratch{};
    std::vector<double> magmaOceanLateralHeatFluxWattsPerSquareMeter{};
    bool hasCachedMagmaOceanLateralFlux = false;
    double cachedMagmaLateralMeanTemperatureKelvin = 0.0;
    double cachedMagmaLateralMeanLiquidFraction = 0.0;
    double cachedMagmaLateralGreenhouseFactor = 1.0;
    double cachedMagmaLateralSolarConstantWattsPerSquareMeter = 0.0;
    double cachedMagmaLateralBareBondAlbedo = 0.0;
    std::uint32_t substepsSinceMagmaLateralRefresh = 0U;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(surfaceScan.waterDepthMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(surfaceScan.surfaceBoundaryHeightMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(magmaOceanAbsorbedSolarFluxScratch, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(magmaOceanRedistributionEfficiencyScratch, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(magmaOceanLateralHeatFluxWattsPerSquareMeter, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(surfaceScan.waterDepthMeters);
        scratchMemory::returnPooledVector(surfaceScan.surfaceBoundaryHeightMeters);
        scratchMemory::returnPooledVector(magmaOceanAbsorbedSolarFluxScratch);
        scratchMemory::returnPooledVector(magmaOceanRedistributionEfficiencyScratch);
        scratchMemory::returnPooledVector(magmaOceanLateralHeatFluxWattsPerSquareMeter);
    }
};

} // namespace derivean::simulation::columnThermal
