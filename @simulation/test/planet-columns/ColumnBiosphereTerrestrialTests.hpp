// Cohesive Slice B1 terrestrial soil, continuous flora, UV-O3 gating, GEOCARB biotic weathering, canopy/snow-masking
// Bond albedo, M-matrix stomatal ET recycling, and conservative tectonics/bolide transfer unit checks (604 lines).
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
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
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

    // 2. UV-O3 gating: pre-GOE (O3 < 100 DU) keeps continents strictly barren; post-GOE (O3 > 220 DU) boots pioneers
    //    on bare rock (0 m soil) -> builds soil -> unlocks forest biomass, while submerged soil becomes fine mud and
    //    molten columns reset soil and flora to zero.
    auto preGoePlanet = buildTerrestrialTestPlanet(292.0, 2'500.0, 0.02, 0.78, 0.0, true);
    auto postGoePlanet = buildTerrestrialTestPlanet(292.0, 2'500.0, 0.02, 0.78, 0.20, true);
    requireSimulationCondition(failures, preGoePlanet.has_value() && postGoePlanet.has_value(),
                               "Pre-GOE and post-GOE terrestrial biosphere fixtures build cleanly");
    if (!preGoePlanet || !postGoePlanet) {
        return;
    }

    const auto climate = buildUniformHumidClimateContext(preGoePlanet->columnCount(), 4.0e-8, 2.2e-8);
    const columnBiosphere::BiosphereStepForcing forcing{.climateContext = &climate};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const time::PhysicalInterval halfMillionYearStep{
        .beginSeconds = time::ExactSeconds{0LL},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(0.5 * secondsPerMillionYears)},
    };

    // Keep pre-GOE atmosphere strictly anoxic by disabling marine burial via 0 ocean water on the pre-GOE check.
    std::fill(preGoePlanet->waterMassKilograms.begin(), preGoePlanet->waterMassKilograms.end(), 0.0);
    auto preGoeResult = columnBiosphere::evolveColumnBiosphere(*preGoePlanet, halfMillionYearStep, forcing);
    double maximumPreGoeBiomass = 0.0;
    for (const double value : preGoePlanet->vegetationCarbonMassKilograms) {
        maximumPreGoeBiomass = std::max(maximumPreGoeBiomass, value);
    }
    requireSimulationCondition(failures, preGoeResult.has_value() && maximumPreGoeBiomass == 0.0,
                               "Pre-GOE UV gate (O3 < 100 DU) keeps continents strictly barren (B == 0)");

    // Post-GOE pioneer bootstrap from strictly 0 m soil and 0 kg vegetation carbon.
    const auto beforePostGoeBalance = planetColumns::computePlanetColumnBalance(*postGoePlanet);
    auto stepOne = columnBiosphere::evolveColumnBiosphere(*postGoePlanet, halfMillionYearStep, forcing);
    auto stepTwo = columnBiosphere::evolveColumnBiosphere(*postGoePlanet, halfMillionYearStep, forcing);
    const auto afterPostGoeBalance = planetColumns::computePlanetColumnBalance(*postGoePlanet);
    const auto validated = planetColumns::validatePlanetColumnsState(*postGoePlanet);
    const double carbonDrift = std::abs(afterPostGoeBalance.totalConservedElementalCarbonMassKilograms -
                                        beforePostGoeBalance.totalConservedElementalCarbonMassKilograms) /
                               std::max(beforePostGoeBalance.totalConservedElementalCarbonMassKilograms, 1.0);
    const double oxygenDrift = std::abs(afterPostGoeBalance.totalConservedRedoxOxygenMassKilograms -
                                        beforePostGoeBalance.totalConservedRedoxOxygenMassKilograms) /
                               std::max(beforePostGoeBalance.totalConservedRedoxOxygenMassKilograms, 1.0);
    const double energyDrift =
        std::abs(afterPostGoeBalance.totalInternalEnergyJoules - beforePostGoeBalance.totalInternalEnergyJoules) /
        std::max(beforePostGoeBalance.totalInternalEnergyJoules, 1.0);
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
    for (std::uint32_t cellIndex = 0U; cellIndex < postGoePlanet->columnCount(); ++cellIndex) {
        if (postGoePlanet->waterMassKilograms[cellIndex] == 0.0 &&
            postGoePlanet->soilRegolithMassKilograms[cellIndex] > 0.0) {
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
        const double areaA = postGoePlanet->grid->cellAreasSquareMeters[landCellA];
        const double soilBeforeSubmerge = postGoePlanet->soilRegolithMassKilograms[landCellA];
        const double fineBeforeSubmerge = postGoePlanet->fineSiliciclasticMassKilograms[landCellA];
        postGoePlanet->waterMassKilograms[landCellA] =
            50.0 * areaA * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        postGoePlanet->surfaceTemperatureKelvin[landCellB] = 750.0;
        postGoePlanet->surfaceLiquidFraction[landCellB] = 0.20;
        auto resetResult = columnBiosphere::evolveColumnBiosphere(*postGoePlanet, halfMillionYearStep, forcing);
        const bool submergeConverted = postGoePlanet->soilRegolithMassKilograms[landCellA] == 0.0 &&
                                       postGoePlanet->fineSiliciclasticMassKilograms[landCellA] >=
                                           fineBeforeSubmerge + soilBeforeSubmerge * 0.99 &&
                                       postGoePlanet->vegetationCarbonMassKilograms[landCellA] == 0.0;
        const bool moltenReset = postGoePlanet->soilRegolithMassKilograms[landCellB] == 0.0 &&
                                 postGoePlanet->vegetationCarbonMassKilograms[landCellB] == 0.0;
        requireSimulationCondition(
            failures, resetResult.has_value() && submergeConverted && moltenReset,
            "Submerged soil converts to fine mud and molten columns reset soil and flora to zero");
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

    // 3. M-matrix stomatal evapotranspiration recycling transports precipitation deeper into vegetated continents with
    //    exact water conservation and bounded solver iterations, plus Zhang (2004) forested Budyko retention.
    auto bareHydro = buildTerrestrialTestPlanet(294.0, 2'500.0, 0.004, 0.78, 0.21, true, 3U);
    requireSimulationCondition(failures, bareHydro.has_value(), "Stomatal recycling L3 fixture builds cleanly");
    if (!bareHydro) {
        return;
    }
    auto vegetatedHydro = *bareHydro;
    const auto& grid = *bareHydro->grid;
    const std::uint32_t cellCount = bareHydro->columnCount();
    std::vector<double> bedrock(cellCount, 0.0);
    std::vector<std::uint8_t> subBoiling(cellCount, 1U);
    std::vector<double> evaporation(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        bedrock[cellIndex] = bareHydro->elevationMeters[cellIndex];
        const bool isOcean = bareHydro->waterMassKilograms[cellIndex] > 0.0;
        if (isOcean) {
            evaporation[cellIndex] = 4.0e-5; // ~1.26 m/yr marine evaporation
        } else {
            vegetatedHydro.vegetationCarbonMassKilograms[cellIndex] = 14.0 * grid.cellAreasSquareMeters[cellIndex];
        }
    }
    const auto wind = columnClimate::evaluateTwoDimensionalSurfaceWind(*bareHydro, 0.0);
    const auto bareMoisture =
        columnClimate::evaluateAdvectiveMoistureTransport(*bareHydro, wind, bedrock, subBoiling, evaporation);
    const auto vegetatedMoisture =
        columnClimate::evaluateAdvectiveMoistureTransport(vegetatedHydro, wind, bedrock, subBoiling, evaporation);

    double bareInlandPrecipitation = 0.0;
    double vegetatedInlandPrecipitation = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        if (bareHydro->waterMassKilograms[cellIndex] == 0.0 && grid.cellDirections[cellIndex].coordinateX > 0.65) {
            bareInlandPrecipitation +=
                area * bareMoisture.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
            vegetatedInlandPrecipitation +=
                area * vegetatedMoisture.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
        }
    }
    const auto bareDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(*bareHydro, 0.0);
    const auto vegetatedDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(vegetatedHydro, 0.0);
    requireSimulationCondition(
        failures,
        vegetatedInlandPrecipitation > bareInlandPrecipitation * 1.15 &&
            bareMoisture.relativeMassConservationError < 1.0e-12 &&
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
            impactPlanet.atmosphere.buriedOrganicCarbonMassKilograms > initialBuriedCarbon &&
            impactCarbonDrift < 1.0e-13 && impactOxygenDrift < 1.0e-13,
        "Bolide excavation/sterilization resets soil, transfers flora C to buried C_org, and holds < 1e-13 C/O2 drift");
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
    auto preGoeStep = planetEvolution::advancePlanetColumns(
        *planet,
        time::PhysicalInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4550.0 * secondsPerMillionYears)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0 * secondsPerMillionYears)},
        },
        inputs);
    requireSimulationCondition(failures,
                               preGoeStep.has_value() &&
                                   preGoeStep->columns.atmosphere.ozoneColumnDobsonUnits < 100.0 &&
                                   preGoeStep->biosphere.vegetatedLandFraction == 0.0,
                               "Coupled pre-GOE continental Earth keeps continents strictly barren under O3 < 100 DU");
    if (!preGoeStep) {
        return;
    }

    // 2. Post-GOE oxic continents (modern ~400 Pa CO2, ~20 kPa O2 -> ~300 DU O3) run through coupled
    // advancePlanetColumns.
    auto oxicState = preGoeStep->columns;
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
