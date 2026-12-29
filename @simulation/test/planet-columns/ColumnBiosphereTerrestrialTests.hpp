// Cohesive Slice B1 terrestrial soil, continuous flora, UV-O3 gating, GEOCARB biotic weathering, canopy/snow-masking
// Bond albedo, M-matrix stomatal ET recycling, surface-melt gating, and conservative tectonics/bolide checks (911
// lines).
#pragma once

#include "SimulationTestSupport.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereWeathering.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-biosphere/fn/EvaluateTerrestrialFloraLaws.hpp"
#include "column-biosphere/fn/EvolveColumnBiosphere.hpp"
#include "column-biosphere/fn/InternalTerrestrialBiosphereHelpers.hpp"
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-impacts/fn/ColumnImpactExcavation.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <expected>
#include <numbers>
#include <string>
#include <vector>

namespace derivean::simulation::test::biosphereDetail {

[[nodiscard]] inline std::expected<planetColumns::PlanetColumns, std::string> buildTerrestrialTestPlanet(
    double surfaceTemperatureKelvin, double oceanDepthMeters, double carbonDioxideBars, double nitrogenBars,
    double oxygenBars, bool enableBiosphere, std::uint32_t subdivisionLevel = 2U) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.initialPotentialTemperatureKelvin = 1200.0;
    parameters.enableAtmosphere = true;
    parameters.enableBiosphere = enableBiosphere;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return initialized;
    }

    auto columns = std::move(*initialized);
    const auto& grid = *columns.grid;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double radius = columns.parameters.referenceRadiusMeters;
    const double area = 4.0 * std::numbers::pi * radius * radius;
    const double massPerBar = 1.0e5 * (area / gravity);
    const std::uint32_t cellCount = columns.columnCount();

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool isOcean = oceanDepthMeters > 0.0 && (grid.cellDirections[cellIndex].coordinateX <= 0.0);
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
        columns.crustTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
        columns.surfaceLiquidFraction[cellIndex] = 0.0;
        if (!isOcean) {
            columns.felsicThicknessMeters[cellIndex] = 28'000.0;
            columns.felsicMassKilograms[cellIndex] =
                28'000.0 * cellArea * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        }
        const double crustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] +
                                 columns.surfaceIronMassKilograms[cellIndex];
        columns.crustInternalEnergyJoules[cellIndex] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(surfaceTemperatureKelvin);
        columns.waterMassKilograms[cellIndex] =
            isOcean ? (oceanDepthMeters * cellArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter) : 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.0;
        columns.elevationMeters[cellIndex] = isOcean ? -2'000.0 : 800.0;
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);

    auto& atmosphere = columns.atmosphere;
    atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    atmosphere.atmosphericCarbonDioxideMassKilograms = carbonDioxideBars * massPerBar;
    atmosphere.atmosphericNitrogenMassKilograms = nitrogenBars * massPerBar;
    atmosphere.atmosphericOxygenMassKilograms = oxygenBars * massPerBar;
    atmosphere.crustCarbonateCarbonDioxideMassKilograms = 2.0e20;
    const auto surface = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, nullptr);
    atmosphere.volatileAndAtmosphereInternalEnergyJoules = columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
        atmosphere, surface.meanSurfaceTemperatureKelvin, surface.meanMantleTemperatureKelvin,
        surface.totalSpatialSurfaceWaterMassKilograms, surface.totalSpatialSurfaceIceMassKilograms,
        surface.totalSpatialVegetationCarbonMassKilograms);
    atmosphere.lastEquilibratedMantleTemperatureKelvin = surface.meanMantleTemperatureKelvin;
    columnAtmosphere::refreshDerivedAtmosphereState(atmosphere, gravity, surface.totalSurfaceAreaSquareMeters,
                                                    surface.meanSurfaceTemperatureKelvin, surface.meanBareBondAlbedo,
                                                    surface.totalSpatialSurfaceWaterMassKilograms);
    return columns;
}

[[nodiscard]] inline columnHydrosphere::HydrosphereErosionClimateContext buildUniformHumidClimateContext(
    std::size_t cellCount, double grossPrecipitationMetersPerSecond, double potentialEvaporationMetersPerSecond) {
    columnHydrosphere::HydrosphereErosionClimateContext climate{};
    climate.valid = true;
    climate.subBoilingMask.assign(cellCount, 1U);
    climate.grossPrecipitationMetersPerSecond.assign(cellCount, grossPrecipitationMetersPerSecond);
    climate.potentialEvaporationMetersPerSecond.assign(cellCount, potentialEvaporationMetersPerSecond);
    climate.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    climate.equilibriumGlacierFraction.assign(cellCount, 0.0f);
    return climate;
}

inline void checkHeimsathSoilPioneerBootstrapAndUltravioletGating(int& failures) {
    // 1. Heimsath (1997) soil production asymptote & root-amplification check.
    const double bareEquilibrium = columnBiosphere::advancePedogenicSoilThicknessMeters(0.0, 0.0, 1.0, 5.0e6);
    const double forestEquilibrium = columnBiosphere::advancePedogenicSoilThicknessMeters(0.0, 12.0, 1.0, 5.0e6);
    const double bareRepeat = columnBiosphere::advancePedogenicSoilThicknessMeters(bareEquilibrium, 0.0, 1.0, 1.0e6);
    requireSimulationCondition(
        failures,
        bareEquilibrium > 0.25 && bareEquilibrium < 0.70 && forestEquilibrium > bareEquilibrium * 2.0 &&
            forestEquilibrium < 2.2 && std::abs(bareRepeat - bareEquilibrium) < 1.0e-6,
        "Heimsath soil production converges monotonically to root-amplified Lambert-W asymptote");

    // 1b. Soil sub-partition draw: unlithified clastics -> basement -> lithified clastics without double-counting.
    {
        planetColumns::PlanetColumns partitionColumns{};
        partitionColumns.basaltMassKilograms = {100.0};
        partitionColumns.felsicMassKilograms = {0.0};
        partitionColumns.coarseSiliciclasticMassKilograms = {100.0};
        partitionColumns.fineSiliciclasticMassKilograms = {0.0};
        partitionColumns.soilRegolithMassKilograms = {0.0};
        partitionColumns.crustCarbonateCarbonDioxideMassKilograms = {0.0};
        partitionColumns.sedimentLithificationFraction = {0.5};
        columnBiosphere::detail::applyColumnSoilMassChange(partitionColumns, 0U, 80.0);
        requireSimulationNear(failures, "Soil draw from fully clastic column leaves exact 20 kg coarse",
                              partitionColumns.coarseSiliciclasticMassKilograms[0U], 20.0, 1.0e-12, "kg");
        requireSimulationNear(failures, "Soil draw from fully clastic column reaches exact 80 kg soil",
                              partitionColumns.soilRegolithMassKilograms[0U], 80.0, 1.0e-12, "kg");
    }

    // 1c. Atmospheric mixture specific heat includes O2 (78% N2 / 21% O2 dry Earth air ~= 1011.3 J/(kg*K)).
    {
        atmosphereState::PlanetAtmosphereState earthDryAir{};
        earthDryAir.atmosphericNitrogenMassKilograms = 0.78 * atmosphereState::nitrogenMolarMassKilogramsPerMole;
        earthDryAir.atmosphericOxygenMassKilograms = 0.21 * atmosphereState::oxygenMolarMassKilogramsPerMole;
        const double earthSpecificHeat =
            columnClimate::computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(earthDryAir);
        atmosphereState::PlanetAtmosphereState pureOxygen{};
        pureOxygen.atmosphericOxygenMassKilograms = 1.0;
        const double oxygenSpecificHeat =
            columnClimate::computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(pureOxygen);
        requireSimulationNear(failures, "Earth 78% N2 / 21% O2 mixture c_p ~= 1011.3 J/(kg*K)", earthSpecificHeat,
                              1011.31, 0.5, "J/(kg*K)");
        requireSimulationNear(failures, "Pure O2 specific heat matches NIST 918 J/(kg*K)", oxygenSpecificHeat,
                              atmosphereState::oxygenGasSpecificHeatJoulesPerKilogramKelvin, 1.0e-12, "J/(kg*K)");
    }

    // 2. UV-O3 gating: pre-GOE (O3 < 100 DU) builds abiotic soil while keeping continents strictly barren; post-GOE
    //    (O3 > 220 DU) boots pioneers on bare rock -> builds soil -> unlocks forest biomass, while submerged soil
    //    becomes fine mud and molten columns reset soil and flora to zero.
    auto preGreatOxidationEventPlanet = buildTerrestrialTestPlanet(292.0, 2'500.0, 0.02, 0.78, 0.0, true);
    auto postGreatOxidationEventPlanet = buildTerrestrialTestPlanet(292.0, 2'500.0, 0.02, 0.78, 0.20, true);
    requireSimulationCondition(failures,
                               preGreatOxidationEventPlanet.has_value() && postGreatOxidationEventPlanet.has_value(),
                               "Pre-GOE and post-GOE terrestrial biosphere fixtures build cleanly");
    if (!preGreatOxidationEventPlanet || !postGreatOxidationEventPlanet) {
        return;
    }

    const auto climate = buildUniformHumidClimateContext(preGreatOxidationEventPlanet->columnCount(), 4.0e-8, 2.2e-8);
    const columnBiosphere::BiosphereStepForcing preForcing{.climateContext = &climate};
    // Supply concurrent Earth-scale weathered CO2 throughput on the standalone 50%-rainforest post-GOE bootstrap check
    // so organic carbon burial partitions fresh weathered carbon rather than cannibalizing pre-existing limestone.
    const columnBiosphere::BiosphereStepForcing postForcing{
        .weatheredCarbonDioxideMassKilograms = 3.5e17,
        .climateContext = &climate,
    };
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const time::PhysicalInterval halfMillionYearStep{
        .beginSeconds = time::ExactSeconds{0LL},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(0.5 * secondsPerMillionYears)},
    };

    // Keep pre-GOE atmosphere strictly anoxic by disabling marine burial via 0 ocean water on the pre-GOE check.
    std::fill(preGreatOxidationEventPlanet->waterMassKilograms.begin(),
              preGreatOxidationEventPlanet->waterMassKilograms.end(), 0.0);
    auto preGreatOxidationEventResult =
        columnBiosphere::evolveColumnBiosphere(*preGreatOxidationEventPlanet, halfMillionYearStep, preForcing);
    double maximumPreGreatOxidationEventBiomass = 0.0;
    for (const double value : preGreatOxidationEventPlanet->vegetationCarbonMassKilograms) {
        maximumPreGreatOxidationEventBiomass = std::max(maximumPreGreatOxidationEventBiomass, value);
    }
    requireSimulationCondition(
        failures,
        preGreatOxidationEventResult.has_value() && preGreatOxidationEventResult->meanLandSoilThicknessMeters > 0.2 &&
            maximumPreGreatOxidationEventBiomass == 0.0,
        "Pre-GOE UV gate builds abiotic soil (> 0.2 m) while keeping continents barren (B == 0)");

    // Post-GOE pioneer bootstrap from strictly 0 m soil and 0 kg vegetation carbon.
    const auto beforePostGreatOxidationEventBalance =
        planetColumns::computePlanetColumnBalance(*postGreatOxidationEventPlanet);
    auto stepOne =
        columnBiosphere::evolveColumnBiosphere(*postGreatOxidationEventPlanet, halfMillionYearStep, postForcing);
    auto stepTwo =
        columnBiosphere::evolveColumnBiosphere(*postGreatOxidationEventPlanet, halfMillionYearStep, postForcing);
    const auto afterPostGreatOxidationEventBalance =
        planetColumns::computePlanetColumnBalance(*postGreatOxidationEventPlanet);
    const auto validated = planetColumns::validatePlanetColumnsState(*postGreatOxidationEventPlanet);
    const double carbonDrift =
        std::abs(afterPostGreatOxidationEventBalance.totalConservedElementalCarbonMassKilograms -
                 beforePostGreatOxidationEventBalance.totalConservedElementalCarbonMassKilograms) /
        std::max(beforePostGreatOxidationEventBalance.totalConservedElementalCarbonMassKilograms, 1.0);
    const double oxygenDrift =
        std::abs(afterPostGreatOxidationEventBalance.totalConservedRedoxOxygenMassKilograms -
                 beforePostGreatOxidationEventBalance.totalConservedRedoxOxygenMassKilograms) /
        std::max(beforePostGreatOxidationEventBalance.totalConservedRedoxOxygenMassKilograms, 1.0);
    const double energyDrift = std::abs(afterPostGreatOxidationEventBalance.totalInternalEnergyJoules -
                                        beforePostGreatOxidationEventBalance.totalInternalEnergyJoules) /
                               std::max(beforePostGreatOxidationEventBalance.totalInternalEnergyJoules, 1.0);
    requireSimulationCondition(
        failures,
        stepOne.has_value() && stepTwo.has_value() && validated.has_value() &&
            stepTwo->meanLandSoilThicknessMeters > 0.6 &&
            stepTwo->meanLandBiomassCarbonDensityKilogramsPerSquareMeter > 6.0 &&
            stepTwo->vegetatedLandFraction > 0.90 && carbonDrift < 1.0e-13 && oxygenDrift < 1.0e-13 &&
            energyDrift < 1.0e-13,
        "Post-GOE pioneer bootstrap grows soil and woodland from bare rock with < 1e-13 closure");

    // 3. Submerged soil -> fine mud conversion and hot/molten sterilization reset.
    std::uint32_t landCellA = 0U;
    std::uint32_t landCellB = 0U;
    std::uint32_t foundLand = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < postGreatOxidationEventPlanet->columnCount(); ++cellIndex) {
        if (postGreatOxidationEventPlanet->waterMassKilograms[cellIndex] == 0.0 &&
            postGreatOxidationEventPlanet->soilRegolithMassKilograms[cellIndex] > 0.0) {
            if (foundLand == 0U) {
                landCellA = cellIndex;
            } else if (foundLand == 1U) {
                landCellB = cellIndex;
            }
            ++foundLand;
        }
    }
    requireSimulationCondition(failures, foundLand >= 2U,
                               "Post-GOE fixture has vegetated land columns for reset tests");
    if (foundLand >= 2U) {
        const double areaA = postGreatOxidationEventPlanet->grid->cellAreasSquareMeters[landCellA];
        const double soilBeforeSubmerge = postGreatOxidationEventPlanet->soilRegolithMassKilograms[landCellA];
        const double fineBeforeSubmerge = postGreatOxidationEventPlanet->fineSiliciclasticMassKilograms[landCellA];
        postGreatOxidationEventPlanet->waterMassKilograms[landCellA] =
            50.0 * areaA * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        postGreatOxidationEventPlanet->surfaceTemperatureKelvin[landCellB] = 750.0;
        postGreatOxidationEventPlanet->surfaceLiquidFraction[landCellB] = 0.20;
        auto resetResult =
            columnBiosphere::evolveColumnBiosphere(*postGreatOxidationEventPlanet, halfMillionYearStep, postForcing);
        const bool submergeConverted = postGreatOxidationEventPlanet->soilRegolithMassKilograms[landCellA] == 0.0 &&
                                       postGreatOxidationEventPlanet->fineSiliciclasticMassKilograms[landCellA] >=
                                           fineBeforeSubmerge + soilBeforeSubmerge * 0.99 &&
                                       postGreatOxidationEventPlanet->vegetationCarbonMassKilograms[landCellA] == 0.0;
        const bool moltenReset = postGreatOxidationEventPlanet->soilRegolithMassKilograms[landCellB] == 0.0 &&
                                 postGreatOxidationEventPlanet->vegetationCarbonMassKilograms[landCellB] == 0.0;
        requireSimulationCondition(
            failures, resetResult.has_value() && submergeConverted && moltenReset,
            "Submerged soil converts to fine mud and molten columns reset soil and flora to zero");
    }

    // 4. Tiny-CO2 drawdown clamping preserves exact < 1e-13 elemental C, redox O2, and mass closure when CO2 depletes,
    //    AND scales proportionally across all demanding columns independent of Voronoi cell index ordering.
    auto lowCarbonDioxidePlanet = buildTerrestrialTestPlanet(292.0, 2'500.0, 1.0e-5, 0.78, 0.21, true);
    if (lowCarbonDioxidePlanet) {
        std::fill(lowCarbonDioxidePlanet->waterMassKilograms.begin(), lowCarbonDioxidePlanet->waterMassKilograms.end(),
                  0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < lowCarbonDioxidePlanet->columnCount(); ++cellIndex) {
            const double area = lowCarbonDioxidePlanet->grid->cellAreasSquareMeters[cellIndex];
            lowCarbonDioxidePlanet->soilRegolithMassKilograms[cellIndex] =
                1.0 * area * planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
        }
        const auto beforeLowCarbonDioxide = planetColumns::computePlanetColumnBalance(*lowCarbonDioxidePlanet);
        auto lowCarbonDioxideResult =
            columnBiosphere::evolveColumnBiosphere(*lowCarbonDioxidePlanet, halfMillionYearStep, preForcing);
        const auto afterLowCarbonDioxide = planetColumns::computePlanetColumnBalance(*lowCarbonDioxidePlanet);
        const double lowCarbonDrift = std::abs(afterLowCarbonDioxide.totalConservedElementalCarbonMassKilograms -
                                               beforeLowCarbonDioxide.totalConservedElementalCarbonMassKilograms) /
                                      std::max(beforeLowCarbonDioxide.totalConservedElementalCarbonMassKilograms, 1.0);
        const double lowOxygenDrift = std::abs(afterLowCarbonDioxide.totalConservedRedoxOxygenMassKilograms -
                                               beforeLowCarbonDioxide.totalConservedRedoxOxygenMassKilograms) /
                                      std::max(beforeLowCarbonDioxide.totalConservedRedoxOxygenMassKilograms, 1.0);
        const double lowMassDrift =
            std::abs(afterLowCarbonDioxide.totalMassKilograms - beforeLowCarbonDioxide.totalMassKilograms) /
            std::max(beforeLowCarbonDioxide.totalMassKilograms, 1.0);
        double minimumBiomassDensity = 1.0e30;
        double maximumBiomassDensity = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < lowCarbonDioxidePlanet->columnCount(); ++cellIndex) {
            const double density = columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(
                *lowCarbonDioxidePlanet, cellIndex);
            minimumBiomassDensity = std::min(minimumBiomassDensity, density);
            maximumBiomassDensity = std::max(maximumBiomassDensity, density);
        }
        const bool indexOrderInvariantClamping =
            maximumBiomassDensity > 0.0 &&
            (maximumBiomassDensity - minimumBiomassDensity) <= 1.0e-12 * maximumBiomassDensity;
        requireSimulationCondition(
            failures,
            lowCarbonDioxideResult.has_value() &&
                lowCarbonDioxidePlanet->atmosphere.atmosphericCarbonDioxideMassKilograms >= 0.0 &&
                indexOrderInvariantClamping && lowCarbonDrift < 1.0e-13 && lowOxygenDrift < 1.0e-13 &&
                lowMassDrift < 1.0e-13,
            "CO2-limited flora growth scales proportionally independent of cell index order with < 1e-13 closure");
    }
}

inline void checkGeocarbWeatheringAlbedoAndStomatalRecycling(int& failures) {
    // 1. GEOCARB biotic silicate weathering: 0.25x bare -> 1.0x vegetated (4x amplification), exact 1.0x when disabled.
    const double bareFactor = columnBiosphere::evaluateGeocarbBioticWeatheringMultiplier(0.0, true);
    const double vegetatedFactor = columnBiosphere::evaluateGeocarbBioticWeatheringMultiplier(1.0, true);
    const double abioticFactor = columnBiosphere::evaluateGeocarbBioticWeatheringMultiplier(0.0, false);
    requireSimulationNear(failures, "GEOCARB abiotic bare continent baseline is 0.25x", bareFactor, 0.25, 1.0e-12, "");
    requireSimulationNear(failures, "GEOCARB fully vegetated continent reaches 1.00x (4x amplification)",
                          vegetatedFactor, 1.0, 1.0e-12, "");
    requireSimulationNear(failures, "GEOCARB multiplier is exact 1.0 when enableBiosphere == false", abioticFactor, 1.0,
                          1.0e-15, "");

    auto bareContinent = buildTerrestrialTestPlanet(290.0, 2'500.0, 0.01, 0.79, 0.20, true);
    auto greenContinent = buildTerrestrialTestPlanet(290.0, 2'500.0, 0.01, 0.79, 0.20, true);
    requireSimulationCondition(failures, bareContinent.has_value() && greenContinent.has_value(),
                               "Weathering comparison fixtures build cleanly");
    if (bareContinent && greenContinent) {
        for (std::uint32_t cellIndex = 0U; cellIndex < greenContinent->columnCount(); ++cellIndex) {
            if (greenContinent->waterMassKilograms[cellIndex] == 0.0) {
                greenContinent->vegetationCarbonMassKilograms[cellIndex] =
                    15.0 * greenContinent->grid->cellAreasSquareMeters[cellIndex];
            }
        }
        const auto bareSurface = columnAtmosphere::summarizeGlobalSurfaceColumns(*bareContinent, nullptr);
        const auto greenSurface = columnAtmosphere::summarizeGlobalSurfaceColumns(*greenContinent, nullptr);
        requireSimulationCondition(
            failures,
            greenSurface.continentalBioticWeatheringMultiplier >
                3.5 * bareSurface.continentalBioticWeatheringMultiplier,
            "Global surface summary reflects ~4x GEOCARB biotic weathering amplification on vegetated continents");
    }

    // 2. Canopy & Betts (2000) boreal snow-masking Bond albedo (and exact abiotic parity at B == 0).
    const double bareFelsicAlbedo =
        columnHydrosphere::computeColumnSurfaceBondAlbedo(0.0, 1.0, 0.0, 0.0, 0.0, 288.0, 0.0, 0.0);
    const double bareFelsicDefault =
        columnHydrosphere::computeColumnSurfaceBondAlbedo(0.0, 1.0, 0.0, 0.0, 0.0, 288.0, 0.0);
    const double grasslandAlbedo =
        columnHydrosphere::computeColumnSurfaceBondAlbedo(0.0, 1.0, 0.0, 0.0, 0.0, 288.0, 0.0, 1.0);
    const double forestAlbedo =
        columnHydrosphere::computeColumnSurfaceBondAlbedo(0.0, 1.0, 0.0, 0.0, 0.0, 288.0, 0.0, 15.0);
    const double bareSnowAlbedo =
        columnHydrosphere::computeColumnSurfaceBondAlbedo(0.0, 1.0, 0.0, 0.0, 0.0, 265.0, 1.0, 0.0);
    const double borealForestSnowAlbedo =
        columnHydrosphere::computeColumnSurfaceBondAlbedo(0.0, 1.0, 0.0, 0.0, 0.0, 265.0, 1.0, 15.0);
    requireSimulationCondition(failures,
                               bareFelsicAlbedo == bareFelsicDefault && forestAlbedo < grasslandAlbedo &&
                                   forestAlbedo < 0.15 && bareSnowAlbedo > 0.60 &&
                                   borealForestSnowAlbedo < bareSnowAlbedo - 0.25 && borealForestSnowAlbedo > 0.30,
                               "Canopy and Betts boreal snow-masking Bond albedo lower dry and snowy land albedos");

    // 3. Zhang (2004) forested Budyko Fu(omega = 2.84) curve without double-counting and overflow-safe high-Phi guard.
    const double bareBudykoAtOne = columnHydrosphere::evaluateBudykoEvaporativeIndex(1.0, 0.0);
    const double defaultBudykoAtOne = columnHydrosphere::evaluateBudykoEvaporativeIndex(1.0);
    const double forestBudykoAtOne = columnHydrosphere::evaluateBudykoEvaporativeIndex(1.0, 1.0);
    const double forestBudykoExtremeArid = columnHydrosphere::evaluateBudykoEvaporativeIndex(1.0e8, 1.0);
    requireSimulationCondition(failures, bareBudykoAtOne == defaultBudykoAtOne,
                               "Budyko evaporative index has exact abiotic parity at canopyCoverFraction == 0");
    requireSimulationNear(failures, "Forested Budyko at Phi = 1 matches Zhang (2004) omega = 2.84 (~0.7236)",
                          forestBudykoAtOne, 2.0 - std::pow(2.0, 1.0 / 2.84), 1.0e-6, "");
    requireSimulationCondition(failures, std::isfinite(forestBudykoExtremeArid) && forestBudykoExtremeArid == 1.0,
                               "Forested Budyko at Phi = 1e8 returns finite asymptotic 1.0");

    // 4. M-matrix stomatal evapotranspiration recycling transports precipitation deeper into vegetated continents with
    //    exact water conservation and bounded solver iterations.
    auto bareHydrology = buildTerrestrialTestPlanet(294.0, 2'500.0, 0.004, 0.78, 0.21, true, 3U);
    requireSimulationCondition(failures, bareHydrology.has_value(), "Stomatal recycling L3 fixture builds cleanly");
    if (!bareHydrology) {
        return;
    }
    auto vegetatedHydrology = *bareHydrology;
    const auto& grid = *bareHydrology->grid;
    const std::uint32_t cellCount = bareHydrology->columnCount();
    std::vector<double> bedrock(cellCount, 0.0);
    std::vector<std::uint8_t> subBoiling(cellCount, 1U);
    std::vector<double> evaporation(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        bedrock[cellIndex] = bareHydrology->elevationMeters[cellIndex];
        const bool isOcean = bareHydrology->waterMassKilograms[cellIndex] > 0.0;
        if (isOcean) {
            evaporation[cellIndex] = 4.0e-5; // ~1.26 m/yr marine evaporation
        } else {
            vegetatedHydrology.vegetationCarbonMassKilograms[cellIndex] = 14.0 * grid.cellAreasSquareMeters[cellIndex];
        }
    }
    const auto wind = columnClimate::evaluateTwoDimensionalSurfaceWind(*bareHydrology, 0.0);
    const auto bareMoisture =
        columnClimate::evaluateAdvectiveMoistureTransport(*bareHydrology, wind, bedrock, subBoiling, evaporation);
    const auto vegetatedMoisture =
        columnClimate::evaluateAdvectiveMoistureTransport(vegetatedHydrology, wind, bedrock, subBoiling, evaporation);

    double bareInlandPrecipitation = 0.0;
    double vegetatedInlandPrecipitation = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        if (bareHydrology->waterMassKilograms[cellIndex] == 0.0 && grid.cellDirections[cellIndex].coordinateX > 0.65) {
            bareInlandPrecipitation +=
                area * bareMoisture.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
            vegetatedInlandPrecipitation +=
                area * vegetatedMoisture.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
        }
    }
    const auto bareDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(*bareHydrology, 0.0);
    const auto vegetatedDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(vegetatedHydrology, 0.0);
    requireSimulationCondition(
        failures,
        vegetatedInlandPrecipitation > bareInlandPrecipitation * 1.15 && !bareMoisture.hasActiveStomatalRecycling &&
            vegetatedMoisture.hasActiveStomatalRecycling && bareMoisture.relativeMassConservationError < 1.0e-12 &&
            vegetatedMoisture.relativeMassConservationError < 1.0e-12 &&
            bareDrainage.grossPrecipitationMetersPerSecond.size() == cellCount &&
            vegetatedDrainage.grossPrecipitationMetersPerSecond.size() == cellCount,
        "M-matrix stomatal ET recycling boosts inland rainfall (> +15%) with exact water mass conservation");
}

inline void checkTectonicsAndBolideConservativeBiosphereTransfer(int& failures) {
    auto planet = buildTerrestrialTestPlanet(290.0, 2'500.0, 0.01, 0.78, 0.21, true, 2U);
    requireSimulationCondition(failures, planet.has_value(), "Tectonics/bolide biosphere conservation fixture builds");
    if (!planet) {
        return;
    }
    const auto& grid = *planet->grid;
    std::uint32_t impactTargetCell = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < planet->columnCount(); ++cellIndex) {
        if (planet->waterMassKilograms[cellIndex] == 0.0) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            planet->soilRegolithMassKilograms[cellIndex] =
                1.0 * area * planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
            planet->vegetationCarbonMassKilograms[cellIndex] = 10.0 * area;
            impactTargetCell = cellIndex;
        }
    }
    const auto surface = columnAtmosphere::summarizeGlobalSurfaceColumns(*planet, nullptr);
    planet->atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
            planet->atmosphere, surface.meanSurfaceTemperatureKelvin, surface.meanMantleTemperatureKelvin,
            surface.totalSpatialSurfaceWaterMassKilograms, surface.totalSpatialSurfaceIceMassKilograms,
            surface.totalSpatialVegetationCarbonMassKilograms);

    // 1. Tectonic advection + crustal differentiation/resurfacing preserves elemental C, O2, total mass, and energy.
    auto tectonicPlanet = *planet;
    const auto beforeTectonics = planetColumns::computePlanetColumnBalance(tectonicPlanet);
    const time::PhysicalInterval tectonicsInterval{
        .beginSeconds = time::ExactSeconds{0LL},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
    };
    auto tectonicsResult = columnTectonics::evolveColumnTectonics(tectonicPlanet, tectonicsInterval);
    const auto afterTectonics = planetColumns::computePlanetColumnBalance(tectonicPlanet);
    const auto validatedTectonics = planetColumns::validatePlanetColumnsState(tectonicPlanet);
    const double tectonicCarbonDrift = std::abs(afterTectonics.totalConservedElementalCarbonMassKilograms -
                                                beforeTectonics.totalConservedElementalCarbonMassKilograms) /
                                       std::max(beforeTectonics.totalConservedElementalCarbonMassKilograms, 1.0);
    const double tectonicOxygenDrift = std::abs(afterTectonics.totalConservedRedoxOxygenMassKilograms -
                                                beforeTectonics.totalConservedRedoxOxygenMassKilograms) /
                                       std::max(beforeTectonics.totalConservedRedoxOxygenMassKilograms, 1.0);
    const double tectonicMassDrift = std::abs(afterTectonics.totalMassKilograms - beforeTectonics.totalMassKilograms) /
                                     std::max(beforeTectonics.totalMassKilograms, 1.0);
    const double tectonicEnergyDrift =
        std::abs(afterTectonics.totalInternalEnergyJoules - beforeTectonics.totalInternalEnergyJoules) /
        std::max(beforeTectonics.totalInternalEnergyJoules, 1.0);
    requireSimulationCondition(
        failures,
        tectonicsResult.has_value() && validatedTectonics.has_value() && tectonicCarbonDrift < 1.0e-13 &&
            tectonicOxygenDrift < 1.0e-13 && tectonicMassDrift < 1.0e-13 && tectonicEnergyDrift < 1.0e-13,
        "Tectonic advection and differentiation conserve soil/flora C, O2, mass, energy < 1e-13");

    // 2. Bolide impact excavation + thermal sterilization transfers vegetation C to buriedOrganicCarbon with < 1e-13
    //    elemental C, redox O2, and mass closure.
    auto impactPlanet = *planet;
    const auto beforeImpact = planetColumns::computePlanetColumnBalance(impactPlanet);
    const double initialBuriedCarbon = impactPlanet.atmosphere.buriedOrganicCarbonMassKilograms;
    const double initialAtmosphericCarbonDioxide = impactPlanet.atmosphere.atmosphericCarbonDioxideMassKilograms;
    const double initialAtmosphericOxygen = impactPlanet.atmosphere.atmosphericOxygenMassKilograms;
    const auto speciesCatalog = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double gravity = impactPlanet.parameters.surfaceGravityMetersPerSecondSquared;
    const double radius = impactPlanet.parameters.referenceRadiusMeters;
    const double escapeVelocity = std::sqrt(2.0 * gravity * radius);
    const double cellSpacing = std::sqrt(grid.cellAreasSquareMeters[impactTargetCell]);
    const double projectileRadiusMeters = 250'000.0;
    const double projectileDensity = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
    const double projectileMass = (4.0 / 3.0) * std::numbers::pi * projectileRadiusMeters * projectileRadiusMeters *
                                  projectileRadiusMeters * projectileDensity;
    const double impactSpeed = 20'000.0;
    const crustalImpacts::PhysicalBolideImpactEvent bolide{
        .impactTimeSeconds = 1'000.0,
        .impactWholeSeconds = 1'000LL,
        .impactDirectionUnit = grid.cellDirections[impactTargetCell],
        .projectileMassKilograms = projectileMass,
        .projectileDensityKilogramsPerCubicMeter = projectileDensity,
        .projectileSpeciesKey = speciesCatalog.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = impactSpeed,
        .impactAngleRadians = 0.7853981633974483,
        .kineticEnergyJoules = 0.5 * projectileMass * impactSpeed * impactSpeed,
    };
    columnImpacts::ColumnImpactApplicationWorkspace workspace{};
    columnImpacts::ColumnImpactStepSummary impactSummary{};
    auto impactResult = columnImpacts::applyBolideImpactToColumns(impactPlanet, bolide, speciesCatalog, escapeVelocity,
                                                                  cellSpacing, workspace, impactSummary);
    const auto afterImpact = planetColumns::computePlanetColumnBalance(impactPlanet);
    const auto validatedImpact = planetColumns::validatePlanetColumnsState(impactPlanet);
    const double escapedCarbonDioxideDelta = afterImpact.cumulativeEscapedCarbonDioxideMassKilograms -
                                             beforeImpact.cumulativeEscapedCarbonDioxideMassKilograms;
    const double bolideCarbonDioxideDelta = afterImpact.cumulativeBolideDeliveredCarbonDioxideMassKilograms -
                                            beforeImpact.cumulativeBolideDeliveredCarbonDioxideMassKilograms;
    const double escapedOxygenDelta =
        afterImpact.cumulativeEscapedOxygenMassKilograms - beforeImpact.cumulativeEscapedOxygenMassKilograms;
    const double impactCarbonDrift = std::abs((afterImpact.totalConservedElementalCarbonMassKilograms -
                                               beforeImpact.totalConservedElementalCarbonMassKilograms) +
                                              atmosphereState::carbonMassFractionOfCarbonDioxide *
                                                  (escapedCarbonDioxideDelta - bolideCarbonDioxideDelta)) /
                                     std::max(beforeImpact.totalConservedElementalCarbonMassKilograms, 1.0);
    const double impactOxygenDrift = std::abs((afterImpact.totalConservedRedoxOxygenMassKilograms -
                                               beforeImpact.totalConservedRedoxOxygenMassKilograms) +
                                              escapedOxygenDelta +
                                              atmosphereState::oxygenMassFractionOfCarbonDioxide *
                                                  (escapedCarbonDioxideDelta - bolideCarbonDioxideDelta)) /
                                     std::max(beforeImpact.totalConservedRedoxOxygenMassKilograms, 1.0);
    requireSimulationCondition(
        failures,
        impactResult.has_value() && validatedImpact.has_value() &&
            impactPlanet.soilRegolithMassKilograms[impactTargetCell] == 0.0 &&
            impactPlanet.vegetationCarbonMassKilograms[impactTargetCell] == 0.0 &&
            impactPlanet.atmosphere.buriedOrganicCarbonMassKilograms == initialBuriedCarbon &&
            impactPlanet.atmosphere.atmosphericCarbonDioxideMassKilograms > initialAtmosphericCarbonDioxide &&
            impactPlanet.atmosphere.atmosphericOxygenMassKilograms < initialAtmosphericOxygen &&
            impactCarbonDrift < 1.0e-13 && impactOxygenDrift < 1.0e-13,
        "Oxic bolide excavation/sterilization oxidizes destroyed flora C to CO2 (consuming O2) with < 1e-13 drift");

    // 3. Temperate 290 K forest over hot 750 K mid-crust craton survives harmless zero-shock refresh intact, while
    //    surface heating > 600 K oxidizes destroyed vegetation to CO2 under oxic air and buries C_org under anoxic air.
    auto cratonRefreshPlanet = *planet;
    const double cratonCrustMass = cratonRefreshPlanet.basaltMassKilograms[impactTargetCell] +
                                   cratonRefreshPlanet.felsicMassKilograms[impactTargetCell] +
                                   cratonRefreshPlanet.surfaceIronMassKilograms[impactTargetCell];
    const double cratonFelsicFraction = cratonRefreshPlanet.felsicMassKilograms[impactTargetCell] / cratonCrustMass;
    const double cratonIronFraction = cratonRefreshPlanet.surfaceIronMassKilograms[impactTargetCell] / cratonCrustMass;
    cratonRefreshPlanet.surfaceTemperatureKelvin[impactTargetCell] = 290.0;
    cratonRefreshPlanet.crustTemperatureKelvin[impactTargetCell] = 750.0;
    cratonRefreshPlanet.crustInternalEnergyJoules[impactTargetCell] =
        cratonCrustMass *
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(750.0, cratonFelsicFraction, cratonIronFraction);
    const double soilBeforeRefresh = cratonRefreshPlanet.soilRegolithMassKilograms[impactTargetCell];
    const double vegetationBeforeRefresh = cratonRefreshPlanet.vegetationCarbonMassKilograms[impactTargetCell];
    const double buriedBeforeRefresh = cratonRefreshPlanet.atmosphere.buriedOrganicCarbonMassKilograms;
    const double carbonDioxideBeforeRefresh = cratonRefreshPlanet.atmosphere.atmosphericCarbonDioxideMassKilograms;
    const double oxygenBeforeRefresh = cratonRefreshPlanet.atmosphere.atmosphericOxygenMassKilograms;
    columnImpacts::refreshColumnThermalStateAfterImpact(cratonRefreshPlanet, impactTargetCell, 0.0, 0.0);
    const bool hotCratonPreservedForest =
        cratonRefreshPlanet.crustTemperatureKelvin[impactTargetCell] > 700.0 &&
        cratonRefreshPlanet.surfaceLiquidFraction[impactTargetCell] == 0.0 &&
        cratonRefreshPlanet.soilRegolithMassKilograms[impactTargetCell] == soilBeforeRefresh &&
        cratonRefreshPlanet.vegetationCarbonMassKilograms[impactTargetCell] == vegetationBeforeRefresh &&
        cratonRefreshPlanet.atmosphere.buriedOrganicCarbonMassKilograms == buriedBeforeRefresh;
    cratonRefreshPlanet.surfaceTemperatureKelvin[impactTargetCell] = 650.0;
    columnImpacts::refreshColumnThermalStateAfterImpact(cratonRefreshPlanet, impactTargetCell, 0.0, 0.0);
    const double expectedOxidizedCarbonDioxide =
        vegetationBeforeRefresh / atmosphereState::carbonMassFractionOfCarbonDioxide;
    const double expectedConsumedOxygen = expectedOxidizedCarbonDioxide - vegetationBeforeRefresh;
    const bool oxicSurfaceHeatingOxidizedConservatively =
        cratonRefreshPlanet.soilRegolithMassKilograms[impactTargetCell] == 0.0 &&
        cratonRefreshPlanet.vegetationCarbonMassKilograms[impactTargetCell] == 0.0 &&
        cratonRefreshPlanet.atmosphere.buriedOrganicCarbonMassKilograms == buriedBeforeRefresh &&
        std::abs((cratonRefreshPlanet.atmosphere.atmosphericCarbonDioxideMassKilograms - carbonDioxideBeforeRefresh) -
                 expectedOxidizedCarbonDioxide) < 1.0e-12 * std::max(expectedOxidizedCarbonDioxide, 1.0) &&
        std::abs((oxygenBeforeRefresh - cratonRefreshPlanet.atmosphere.atmosphericOxygenMassKilograms) -
                 expectedConsumedOxygen) < 1.0e-12 * std::max(expectedConsumedOxygen, 1.0);

    // Anoxic counterpart: with zero atmospheric O2, sterilized vegetation transfers conservatively to buried C_org.
    auto anoxicRefreshPlanet = *planet;
    anoxicRefreshPlanet.atmosphere.atmosphericOxygenMassKilograms = 0.0;
    anoxicRefreshPlanet.surfaceTemperatureKelvin[impactTargetCell] = 650.0;
    const double anoxicBuriedBefore = anoxicRefreshPlanet.atmosphere.buriedOrganicCarbonMassKilograms;
    const double anoxicVegetationBefore = anoxicRefreshPlanet.vegetationCarbonMassKilograms[impactTargetCell];
    columnImpacts::refreshColumnThermalStateAfterImpact(anoxicRefreshPlanet, impactTargetCell, 0.0, 0.0);
    const bool anoxicSurfaceHeatingBuriedConservatively =
        anoxicRefreshPlanet.soilRegolithMassKilograms[impactTargetCell] == 0.0 &&
        anoxicRefreshPlanet.vegetationCarbonMassKilograms[impactTargetCell] == 0.0 &&
        std::abs((anoxicRefreshPlanet.atmosphere.buriedOrganicCarbonMassKilograms - anoxicBuriedBefore) -
                 anoxicVegetationBefore) < 1.0e-12 * std::max(anoxicVegetationBefore, 1.0);
    requireSimulationCondition(
        failures,
        hotCratonPreservedForest && oxicSurfaceHeatingOxidizedConservatively &&
            anoxicSurfaceHeatingBuriedConservatively,
        "Impact thermal refresh preserves 290 K forest over 750 K craton, oxidizes flora under oxic air, and buries "
        "flora under anoxic air");

    // 4. Deep lower-crustal partial melt beneath a cool thick solid lithosphere (288-290 K, H_L = 80 km) preserves
    //    terrestrial flora, soil, and biogenic reefs across both EvolveColumnTerrestrialBiosphere and zero-shock
    //    impact thermal refresh, while an exposed thin molten lid (H_L = 1.5 km) still sterilizes them to zero.
    auto deepMeltPlanet = buildTerrestrialTestPlanet(290.0, 2'500.0, 0.02, 0.78, 0.21, true, 2U);
    requireSimulationCondition(failures, deepMeltPlanet.has_value(),
                               "Deep lower-crustal melt biosphere & impact gating fixture builds");
    if (deepMeltPlanet) {
        std::uint32_t thickContinentCell = 0U;
        std::uint32_t thinMoltenCell = 0U;
        std::uint32_t foundDryCells = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < deepMeltPlanet->columnCount(); ++cellIndex) {
            if (deepMeltPlanet->waterMassKilograms[cellIndex] == 0.0) {
                if (foundDryCells == 0U) {
                    thickContinentCell = cellIndex;
                } else if (foundDryCells == 1U) {
                    thinMoltenCell = cellIndex;
                }
                ++foundDryCells;
            }
        }
        if (foundDryCells >= 2U) {
            const auto configureDeepPartialMeltCell = [&](std::uint32_t cellIndex, double lithosphereThicknessMeters,
                                                          double targetLiquidFraction) noexcept {
                const double cellArea = deepMeltPlanet->grid->cellAreasSquareMeters[cellIndex];
                const double crustMass = deepMeltPlanet->basaltMassKilograms[cellIndex] +
                                         deepMeltPlanet->felsicMassKilograms[cellIndex] +
                                         deepMeltPlanet->surfaceIronMassKilograms[cellIndex];
                const double felsicFraction = deepMeltPlanet->felsicMassKilograms[cellIndex] / crustMass;
                const double ironFraction = deepMeltPlanet->surfaceIronMassKilograms[cellIndex] / crustMass;
                const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
                const double partialMeltTemperature =
                    phase.solidusTemperatureKelvin +
                    targetLiquidFraction * (phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin);
                const double specificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                    partialMeltTemperature, felsicFraction, ironFraction);
                const auto thermalState =
                    planetColumns::invertCrustSpecificEnthalpy(specificEnthalpy, felsicFraction, ironFraction);
                deepMeltPlanet->surfaceTemperatureKelvin[cellIndex] = 290.0;
                deepMeltPlanet->lithosphereThicknessMeters[cellIndex] = lithosphereThicknessMeters;
                deepMeltPlanet->crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
                deepMeltPlanet->crustInternalEnergyJoules[cellIndex] = crustMass * specificEnthalpy;
                deepMeltPlanet->surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
                deepMeltPlanet->soilRegolithMassKilograms[cellIndex] =
                    0.8 * cellArea * planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
                deepMeltPlanet->vegetationCarbonMassKilograms[cellIndex] = 8.0 * cellArea;
                deepMeltPlanet->crustCarbonateCarbonDioxideMassKilograms[cellIndex] = 2.0e14;
                deepMeltPlanet->biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] = 1.0e14;
                planetColumns::seedColumnStratigraphyFromBulkScalars(*deepMeltPlanet, cellIndex);
            };
            bool impactRefreshGatedProperly = true;
            constexpr double distalShockHeatJoules = 1.0e14;
            for (const double targetLiquidFraction : {0.30, 0.45}) {
                configureDeepPartialMeltCell(thickContinentCell, 80'000.0, targetLiquidFraction);
                configureDeepPartialMeltCell(thinMoltenCell, 1'500.0, targetLiquidFraction);
                const double thickSoilBefore = deepMeltPlanet->soilRegolithMassKilograms[thickContinentCell];
                const double thickVegetationBefore = deepMeltPlanet->vegetationCarbonMassKilograms[thickContinentCell];
                const double thickReefBefore =
                    deepMeltPlanet->biogenicCarbonateCarbonDioxideMassKilograms[thickContinentCell];

                deepMeltPlanet->crustInternalEnergyJoules[thickContinentCell] += distalShockHeatJoules;
                deepMeltPlanet->crustInternalEnergyJoules[thinMoltenCell] += distalShockHeatJoules;
                columnImpacts::refreshColumnThermalStateAfterImpact(*deepMeltPlanet, thickContinentCell,
                                                                    distalShockHeatJoules, 0.0);
                columnImpacts::refreshColumnThermalStateAfterImpact(*deepMeltPlanet, thinMoltenCell,
                                                                    distalShockHeatJoules, 0.0);
                impactRefreshGatedProperly =
                    impactRefreshGatedProperly && deepMeltPlanet->surfaceLiquidFraction[thickContinentCell] > 0.15 &&
                    std::abs(deepMeltPlanet->surfaceTemperatureKelvin[thickContinentCell] - 290.0) < 1.0e-3 &&
                    deepMeltPlanet->soilRegolithMassKilograms[thickContinentCell] == thickSoilBefore &&
                    deepMeltPlanet->vegetationCarbonMassKilograms[thickContinentCell] == thickVegetationBefore &&
                    deepMeltPlanet->biogenicCarbonateCarbonDioxideMassKilograms[thickContinentCell] ==
                        thickReefBefore &&
                    deepMeltPlanet->soilRegolithMassKilograms[thinMoltenCell] == 0.0 &&
                    deepMeltPlanet->vegetationCarbonMassKilograms[thinMoltenCell] == 0.0 &&
                    deepMeltPlanet->biogenicCarbonateCarbonDioxideMassKilograms[thinMoltenCell] == 0.0 &&
                    (targetLiquidFraction < 0.40 || deepMeltPlanet->surfaceTemperatureKelvin[thinMoltenCell] > 700.0);
            }

            // Giant impact completely melting remaining solid upper crust above pre-existing deep partial melt
            // (phi: 0.65 -> 1.0) on a cool 80 km continent still flashes T_surf > 800 K and sterilizes
            // flora/soil/reefs.
            configureDeepPartialMeltCell(thickContinentCell, 80'000.0, 0.65);
            const double giantCrustMass = deepMeltPlanet->basaltMassKilograms[thickContinentCell] +
                                          deepMeltPlanet->felsicMassKilograms[thickContinentCell] +
                                          deepMeltPlanet->surfaceIronMassKilograms[thickContinentCell];
            const double giantFelsicFraction = deepMeltPlanet->felsicMassKilograms[thickContinentCell] / giantCrustMass;
            const double giantIronFraction =
                deepMeltPlanet->surfaceIronMassKilograms[thickContinentCell] / giantCrustMass;
            const auto giantPhase = planetColumns::computeCrustPhaseProperties(giantFelsicFraction, giantIronFraction);
            const double fullyMoltenEnthalpy = giantCrustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                                                    giantPhase.liquidusTemperatureKelvin + 20.0,
                                                                    giantFelsicFraction, giantIronFraction);
            const double giantRemeltShockHeatJoules =
                std::max(0.0, fullyMoltenEnthalpy - deepMeltPlanet->crustInternalEnergyJoules[thickContinentCell]);
            deepMeltPlanet->crustInternalEnergyJoules[thickContinentCell] = fullyMoltenEnthalpy;
            columnImpacts::refreshColumnThermalStateAfterImpact(*deepMeltPlanet, thickContinentCell,
                                                                giantRemeltShockHeatJoules, 0.0);
            impactRefreshGatedProperly =
                impactRefreshGatedProperly && deepMeltPlanet->surfaceLiquidFraction[thickContinentCell] >= 0.999 &&
                deepMeltPlanet->surfaceTemperatureKelvin[thickContinentCell] > 800.0 &&
                deepMeltPlanet->soilRegolithMassKilograms[thickContinentCell] == 0.0 &&
                deepMeltPlanet->vegetationCarbonMassKilograms[thickContinentCell] == 0.0 &&
                deepMeltPlanet->biogenicCarbonateCarbonDioxideMassKilograms[thickContinentCell] == 0.0;

            configureDeepPartialMeltCell(thickContinentCell, 80'000.0, 0.30);
            configureDeepPartialMeltCell(thinMoltenCell, 1'500.0, 0.30);
            const double thickSoilBefore = deepMeltPlanet->soilRegolithMassKilograms[thickContinentCell];
            const double thickVegetationBefore = deepMeltPlanet->vegetationCarbonMassKilograms[thickContinentCell];
            const auto humidClimate = buildUniformHumidClimateContext(deepMeltPlanet->columnCount(), 4.0e-8, 2.2e-8);
            const columnBiosphere::BiosphereStepForcing deepMeltForcing{
                .weatheredCarbonDioxideMassKilograms = 3.5e17,
                .climateContext = &humidClimate,
            };
            const time::PhysicalInterval halfMillionYearStep{
                .beginSeconds = time::ExactSeconds{0LL},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(0.5e6 * chronology::secondsPerJulianYear)},
            };
            const auto biosphereStep =
                columnBiosphere::evolveColumnBiosphere(*deepMeltPlanet, halfMillionYearStep, deepMeltForcing);
            const bool biosphereGatedProperly =
                biosphereStep.has_value() &&
                deepMeltPlanet->soilRegolithMassKilograms[thickContinentCell] > 0.5 * thickSoilBefore &&
                deepMeltPlanet->vegetationCarbonMassKilograms[thickContinentCell] > 0.5 * thickVegetationBefore &&
                deepMeltPlanet->soilRegolithMassKilograms[thinMoltenCell] == 0.0 &&
                deepMeltPlanet->vegetationCarbonMassKilograms[thinMoltenCell] == 0.0;
            requireSimulationCondition(
                failures, impactRefreshGatedProperly && biosphereGatedProperly,
                "Deep lower-crustal melt beneath cool 80 km lithosphere preserves soil, flora, and reefs in both "
                "biosphere evolution and impact refresh while exposed 1.5 km molten lid sterilizes them");
        }
    }
}

inline void checkCoupledContinentalGreeningAndBiomeSpread(int& failures) {
    // Full coupled advancePlanetColumns verification on an emergent-continent L3 Earth (~35% continents from pole to
    // equator with coastal lowlands, continental interior, and polar cap) checking spontaneous post-GOE greening,
    // realistic soil thickness (~0.3-1.8 m), humid-vs-arid-vs-polar biomass spread, < 1e-13 conservation, and 1T==4T.
    auto planet = buildTerrestrialTestPlanet(292.0, 2'600.0, 0.05, 0.78, 0.0, true, 3U);
    requireSimulationCondition(failures, planet.has_value(), "Coupled continental L3 fixture initializes");
    if (!planet) {
        return;
    }
    const auto& grid = *planet->grid;
    const std::uint32_t cellCount = planet->columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double absoluteLatitude = std::abs(direction.coordinateY);
        const bool isContinent =
            (std::abs(direction.coordinateX) > 0.62 && absoluteLatitude < 0.72) || (direction.coordinateY > 0.86);
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const double localTemperatureKelvin = 304.0 - 44.0 * absoluteLatitude * absoluteLatitude;
        planet->surfaceTemperatureKelvin[cellIndex] = localTemperatureKelvin;
        planet->crustTemperatureKelvin[cellIndex] = localTemperatureKelvin;
        planet->felsicThicknessMeters[cellIndex] = isContinent ? 10'500.0 : 0.0;
        planet->felsicMassKilograms[cellIndex] = planet->felsicThicknessMeters[cellIndex] * area *
                                                 planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        const double crustMass = planet->basaltMassKilograms[cellIndex] + planet->felsicMassKilograms[cellIndex] +
                                 planet->surfaceIronMassKilograms[cellIndex];
        planet->crustInternalEnergyJoules[cellIndex] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(localTemperatureKelvin);
        planet->waterMassKilograms[cellIndex] =
            isContinent ? 0.0 : (1'400.0 * area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(*planet);
    planetColumns::computeColumnIsostasy(*planet);
    const auto preSurface = columnAtmosphere::summarizeGlobalSurfaceColumns(*planet, nullptr);
    planet->atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
            planet->atmosphere, preSurface.meanSurfaceTemperatureKelvin, preSurface.meanMantleTemperatureKelvin,
            preSurface.totalSpatialSurfaceWaterMassKilograms, preSurface.totalSpatialSurfaceIceMassKilograms,
            preSurface.totalSpatialVegetationCarbonMassKilograms);
    const double gravity = planet->parameters.surfaceGravityMetersPerSecondSquared;
    columnAtmosphere::refreshDerivedAtmosphereState(
        planet->atmosphere, gravity, preSurface.totalSurfaceAreaSquareMeters, preSurface.meanSurfaceTemperatureKelvin,
        preSurface.meanBareBondAlbedo, preSurface.totalSpatialSurfaceWaterMassKilograms);

    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;

    // 1. Pre-GOE anoxic step (P_O2 = 0, O3 = 0): continents stay strictly barren (B == 0) despite warm wet climate.
    auto preGreatOxidationEventStep = planetEvolution::advancePlanetColumns(
        *planet,
        time::PhysicalInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4550.0 * secondsPerMillionYears)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0 * secondsPerMillionYears)},
        },
        inputs);
    requireSimulationCondition(failures,
                               preGreatOxidationEventStep.has_value() &&
                                   preGreatOxidationEventStep->columns.atmosphere.ozoneColumnDobsonUnits < 100.0 &&
                                   preGreatOxidationEventStep->biosphere.vegetatedLandFraction == 0.0,
                               "Coupled pre-GOE continental Earth keeps continents strictly barren under O3 < 100 DU");
    if (!preGreatOxidationEventStep) {
        return;
    }

    // 2. Post-GOE oxic continents (modern ~400 Pa CO2, ~20 kPa O2 -> ~300 DU O3) run through coupled
    // advancePlanetColumns.
    auto oxicState = preGreatOxidationEventStep->columns;
    const double surfaceArea = preSurface.totalSurfaceAreaSquareMeters;
    oxicState.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.02e5 * (surfaceArea / gravity);
    oxicState.atmosphere.atmosphericOxygenMassKilograms = 0.20e5 * (surfaceArea / gravity);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double absoluteLatitude = std::abs(grid.cellDirections[cellIndex].coordinateY);
        const double warmTemperature = 304.0 - 44.0 * absoluteLatitude * absoluteLatitude;
        oxicState.surfaceTemperatureKelvin[cellIndex] = warmTemperature;
        oxicState.crustTemperatureKelvin[cellIndex] = warmTemperature;
        const double crustMass = oxicState.basaltMassKilograms[cellIndex] + oxicState.felsicMassKilograms[cellIndex] +
                                 oxicState.surfaceIronMassKilograms[cellIndex];
        oxicState.crustInternalEnergyJoules[cellIndex] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(warmTemperature);
    }
    const auto oxicSurface = columnAtmosphere::summarizeGlobalSurfaceColumns(oxicState, &workQueue);
    oxicState.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
            oxicState.atmosphere, oxicSurface.meanSurfaceTemperatureKelvin, oxicSurface.meanMantleTemperatureKelvin,
            oxicSurface.totalSpatialSurfaceWaterMassKilograms, oxicSurface.totalSpatialSurfaceIceMassKilograms,
            oxicSurface.totalSpatialVegetationCarbonMassKilograms);
    columnAtmosphere::refreshDerivedAtmosphereState(
        oxicState.atmosphere, gravity, surfaceArea, oxicSurface.meanSurfaceTemperatureKelvin,
        oxicSurface.meanBareBondAlbedo, oxicSurface.totalSpatialSurfaceWaterMassKilograms);

    const time::PhysicalInterval oxicInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4558.0 * secondsPerMillionYears)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0 * secondsPerMillionYears)},
    };
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(oxicState, &workQueue);
    auto oxicStep = planetEvolution::advancePlanetColumns(oxicState, oxicInterval, inputs);
    auto oxicStepSingle = planetEvolution::advancePlanetColumns(oxicState, oxicInterval);
    requireSimulationCondition(failures, oxicStep.has_value() && oxicStepSingle.has_value(),
                               "Coupled post-GOE continental greening step succeeds on 1T and 4T");
    if (!oxicStep || !oxicStepSingle) {
        return;
    }

    const auto& finalColumns = oxicStep->columns;
    double landSolidAngle = 0.0;
    double weightedSoil = 0.0;
    double maximumSoilThickness = 0.0;
    double weightedBiomass = 0.0;
    double maximumBiomassDensity = 0.0;
    double vegetatedLand = 0.0;
    double barrenColdOrAridLand = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < finalColumns.columnCount(); ++cellIndex) {
        if (finalColumns.waterMassKilograms[cellIndex] > 0.0) {
            continue;
        }
        const double solidAngle = finalColumns.grid->cellSolidAnglesSteradians[cellIndex];
        const double soilMeters = columnBiosphere::computeColumnSoilThicknessMeters(finalColumns, cellIndex);
        const double biomass =
            columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(finalColumns, cellIndex);
        landSolidAngle += solidAngle;
        weightedSoil += solidAngle * soilMeters;
        maximumSoilThickness = std::max(maximumSoilThickness, soilMeters);
        weightedBiomass += solidAngle * biomass;
        maximumBiomassDensity = std::max(maximumBiomassDensity, biomass);
        if (biomass >= 0.05) {
            vegetatedLand += solidAngle;
        } else {
            barrenColdOrAridLand += solidAngle;
        }
    }
    const double meanSoil = landSolidAngle > 0.0 ? (weightedSoil / landSolidAngle) : 0.0;
    const double meanBiomass = landSolidAngle > 0.0 ? (weightedBiomass / landSolidAngle) : 0.0;
    const double vegetatedLandFraction = landSolidAngle > 0.0 ? (vegetatedLand / landSolidAngle) : 0.0;
    const double barrenLandFraction = landSolidAngle > 0.0 ? (barrenColdOrAridLand / landSolidAngle) : 0.0;

    const auto& afterBalance = oxicStep->balance;
    const double escapedCarbonDioxideDelta = afterBalance.cumulativeEscapedCarbonDioxideMassKilograms -
                                             beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms;
    const double escapedOxygenDelta =
        afterBalance.cumulativeEscapedOxygenMassKilograms - beforeBalance.cumulativeEscapedOxygenMassKilograms;
    const double carbonDrift =
        std::abs((afterBalance.totalConservedElementalCarbonMassKilograms -
                  beforeBalance.totalConservedElementalCarbonMassKilograms) +
                 atmosphereState::carbonMassFractionOfCarbonDioxide * escapedCarbonDioxideDelta) /
        std::max(beforeBalance.totalConservedElementalCarbonMassKilograms, 1.0);
    const double oxygenDrift =
        std::abs((afterBalance.totalConservedRedoxOxygenMassKilograms -
                  beforeBalance.totalConservedRedoxOxygenMassKilograms) +
                 escapedOxygenDelta + atmosphereState::oxygenMassFractionOfCarbonDioxide * escapedCarbonDioxideDelta) /
        std::max(beforeBalance.totalConservedRedoxOxygenMassKilograms, 1.0);
    const bool bitwiseParity =
        oxicStep->columns.soilRegolithMassKilograms == oxicStepSingle->columns.soilRegolithMassKilograms &&
        oxicStep->columns.vegetationCarbonMassKilograms == oxicStepSingle->columns.vegetationCarbonMassKilograms &&
        oxicStep->columns.surfaceTemperatureKelvin == oxicStepSingle->columns.surfaceTemperatureKelvin;

    if (currentTest.verbose) {
        std::printf("  [Coupled Continental L3] land=%.1f%% | soil mean=%.3f m max=%.3f m | B mean=%.2f max=%.2f kg "
                    "C/m2 | veg=%.1f%% barren=%.1f%% | drift(C=%.2e O2=%.2e)\n",
                    100.0 * landSolidAngle / (4.0 * std::numbers::pi), meanSoil, maximumSoilThickness, meanBiomass,
                    maximumBiomassDensity, 100.0 * vegetatedLandFraction, 100.0 * barrenLandFraction, carbonDrift,
                    oxygenDrift);
    }
    requireSimulationCondition(
        failures,
        meanSoil > 0.25 && meanSoil < 1.8 && maximumSoilThickness > 0.8 && maximumBiomassDensity > 8.0 &&
            vegetatedLandFraction > 0.25 && barrenLandFraction > 0.10 && carbonDrift < 1.0e-13 &&
            oxygenDrift < 1.0e-13 && bitwiseParity,
        "Coupled continental Earth grows realistic soils, humid forests vs barren deserts/poles, "
        "< 1e-13 C/O2 drift, and exact 1T == 4T parity");
}

} // namespace derivean::simulation::test::biosphereDetail
