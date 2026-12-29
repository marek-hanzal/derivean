// Cohesive StepClimateTransferCache invalidation verification header (432 lines): covers pressure/temperature drift
// across Thermal #1 -> Hydrosphere #1 -> Thermal #2, Snowball sea-ice freeze-over (0 -> 1), condensate fast-path
// sub-boiling mask expansion (~5% -> ~60%), and orographic elevation / terrestrial vegetation wind-cache invalidation.
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test::columnClimateCacheDetail {

inline void setColumnSurfaceTemperature(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                        double surfaceTemperatureKelvin) {
    columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.crustTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin + 40.0;
    const double crustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
    const double felsicFraction = crustMass > 0.0 ? (columns.felsicMassKilograms[cellIndex] / crustMass) : 0.0;
    columns.crustInternalEnergyJoules[cellIndex] =
        crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(columns.crustTemperatureKelvin[cellIndex],
                                                                          felsicFraction);
    columns.surfaceLiquidFraction[cellIndex] = 0.0;
}

inline void configureCacheFixtureAtmosphere(planetColumns::PlanetColumns& columns, double nitrogenPressurePascals,
                                            double carbonDioxidePressurePascals, double condensedWaterMassKilograms) {
    const double area = columns.grid->totalSurfaceAreaSquareMeters;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    columns.atmosphere = {};
    columns.atmosphere.atmosphericNitrogenMassKilograms = nitrogenPressurePascals * (area / gravity);
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = carbonDioxidePressurePascals * (area / gravity);
    columns.atmosphere.condensedSurfaceWaterMassKilograms = condensedWaterMassKilograms;
    columns.atmosphere.surfacePressurePascals = nitrogenPressurePascals + carbonDioxidePressurePascals;
    const auto surface = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, nullptr);
    columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, area,
                                                    surface.meanSurfaceTemperatureKelvin, surface.meanBareBondAlbedo,
                                                    surface.totalSpatialSurfaceWaterMassKilograms);
    const auto balance = planetColumns::computePlanetColumnBalance(columns);
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
            columns.atmosphere, surface.meanSurfaceTemperatureKelvin, balance.meanMantleTemperatureKelvin,
            balance.waterMassKilograms, balance.surfaceIceMassKilograms);
}

inline planetColumns::PlanetColumns buildOceanContinentCacheFixture(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 4U;
    parameters.seed = 107ULL;
    parameters.enableAtmosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "StepClimateTransferCache L4 fixture initializes");
    if (!initialized) {
        return {};
    }
    auto columns = std::move(*initialized);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isContinent = direction.coordinateX > 0.35;
        columns.basaltMassKilograms[cellIndex] =
            area * 7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        columns.felsicMassKilograms[cellIndex] =
            isContinent ? (area * 32'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) : 0.0;
        columns.lithosphereThicknessMeters[cellIndex] = 80'000.0;
        columns.waterMassKilograms[cellIndex] =
            isContinent ? 0.0 : (area * 3'500.0 * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.0;
        const double absoluteLatitude = std::abs(direction.coordinateY);
        const double surfaceTemperatureKelvin = 294.0 - 44.0 * absoluteLatitude * absoluteLatitude;
        setColumnSurfaceTemperature(columns, cellIndex, surfaceTemperatureKelvin);
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    planetColumns::computeColumnIsostasy(columns);
    configureCacheFixtureAtmosphere(columns, 1.0e5, 40.0, 0.0);
    return columns;
}

inline void verifyOceanDriftAndSeaIceInvalidation(int& failures, core::WorkQueue& workQueue) {
    auto columns = buildOceanContinentCacheFixture(failures);
    if (!columns.grid) {
        return;
    }
    const std::uint32_t cellCount = columns.columnCount();
    const time::PhysicalInterval shortThermalInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationYears *
                                                                     chronology::secondsPerJulianYear)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e4 * chronology::secondsPerJulianYear)},
    };

    // 1. Populate StepClimateTransferCache in Thermal #1, then apply large pressure (3x) and temperature (+14 K) drift
    //    with unchanged ocean mask. Both Hydrosphere #1 and Thermal #2 must invalidate and recompute ocean matching
    //    uncached evaluation.
    columnClimate::StepClimateTransferCache cache{};
    const auto thermalOne = columnThermal::evolveColumnThermal(columns, shortThermalInterval, {}, &workQueue, &cache);
    requireSimulationCondition(failures,
                               thermalOne.has_value() && cache.hasSurfaceWindField && cache.hasOceanCirculationField,
                               "Thermal #1 populates StepClimateTransferCache wind and ocean fields");
    const std::uint64_t generationAfterThermalOne = cache.windGeneration;
    const double initialGyreSverdrups = cache.oceanCirculationField.peakGyreTransportSverdrups;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        setColumnSurfaceTemperature(columns, cellIndex, columns.surfaceTemperatureKelvin[cellIndex] + 14.0);
    }
    configureCacheFixtureAtmosphere(columns, 3.0e5, 40.0, 0.0);

    auto hydrosphereCachedColumns = columns;
    auto hydrosphereUncachedColumns = columns;
    std::vector<double> hydrosphereCachedBasalFlux;
    std::vector<double> hydrosphereUncachedBasalFlux;
    const auto hydrosphereCached =
        columnHydrosphere::evolveColumnHydrosphere(hydrosphereCachedColumns, shortThermalInterval, {}, &workQueue, true,
                                                   nullptr, &hydrosphereCachedBasalFlux, &cache);
    const auto hydrosphereUncached =
        columnHydrosphere::evolveColumnHydrosphere(hydrosphereUncachedColumns, shortThermalInterval, {}, &workQueue,
                                                   true, nullptr, &hydrosphereUncachedBasalFlux, nullptr);
    double maximumHydrosphereBasalMismatch = 0.0;
    if (hydrosphereCachedBasalFlux.size() == cellCount && hydrosphereUncachedBasalFlux.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            maximumHydrosphereBasalMismatch =
                std::max(maximumHydrosphereBasalMismatch,
                         std::abs(hydrosphereCachedBasalFlux[cellIndex] - hydrosphereUncachedBasalFlux[cellIndex]));
        }
    }
    const auto uncachedHydrosphereOcean = columnClimate::evaluatePlanetaryOceanCirculation(
        columns, shortThermalInterval.beginSeconds.toDouble() + 0.5 * shortThermalInterval.durationSeconds.toDouble(),
        &workQueue);
    const double uncachedHydrosphereGyreSverdrups = uncachedHydrosphereOcean.peakGyreTransportSverdrups;
    const double hydrosphereGyreSverdrups = cache.oceanCirculationField.peakGyreTransportSverdrups;

    // Drop pressure strongly (3 bar -> 0.4 bar) without changing ocean mask and run Thermal #2 cached vs uncached.
    configureCacheFixtureAtmosphere(hydrosphereCachedColumns, 0.4e5, 40.0, 0.0);
    auto thermalTwoCachedColumns = hydrosphereCachedColumns;
    auto thermalTwoUncachedColumns = hydrosphereCachedColumns;
    const auto thermalTwoCached =
        columnThermal::evolveColumnThermal(thermalTwoCachedColumns, shortThermalInterval, {}, &workQueue, &cache);
    const auto thermalTwoUncached =
        columnThermal::evolveColumnThermal(thermalTwoUncachedColumns, shortThermalInterval, {}, &workQueue, nullptr);
    double maximumThermalTwoTemperatureMismatch = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumThermalTwoTemperatureMismatch =
            std::max(maximumThermalTwoTemperatureMismatch,
                     std::abs(thermalTwoCachedColumns.surfaceTemperatureKelvin[cellIndex] -
                              thermalTwoUncachedColumns.surfaceTemperatureKelvin[cellIndex]));
    }
    const double thermalTwoGyreSverdrups = cache.oceanCirculationField.peakGyreTransportSverdrups;

    // 2. Snowball freeze-over: surfaceIceFraction 0.0 -> 1.0 with unchanged temperature, pressure, and water mass ->
    //    Thermal #2 must invalidate cached wind and ocean and yield exact zero gyre transport under 100% pack ice.
    auto snowballColumns = buildOceanContinentCacheFixture(failures);
    columnClimate::StepClimateTransferCache snowballCache{};
    const auto warmThermal =
        columnThermal::evolveColumnThermal(snowballColumns, shortThermalInterval, {}, &workQueue, &snowballCache);
    const std::uint64_t warmWindGeneration = snowballCache.windGeneration;
    const double warmGyreSverdrups = snowballCache.oceanCirculationField.peakGyreTransportSverdrups;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (snowballColumns.waterMassKilograms[cellIndex] > 0.0) {
            snowballColumns.surfaceIceFraction[cellIndex] = 1.0;
            snowballColumns.surfaceIceMassKilograms[cellIndex] =
                std::min(snowballColumns.waterMassKilograms[cellIndex],
                         snowballColumns.grid->cellAreasSquareMeters[cellIndex] * 10.0 * 917.0);
        }
    }
    auto snowballCachedColumns = snowballColumns;
    auto snowballUncachedColumns = snowballColumns;
    const auto frozenThermalCached =
        columnThermal::evolveColumnThermal(snowballCachedColumns, shortThermalInterval, {}, &workQueue, &snowballCache);
    const auto frozenThermalUncached =
        columnThermal::evolveColumnThermal(snowballUncachedColumns, shortThermalInterval, {}, &workQueue, nullptr);
    double maximumSnowballTemperatureMismatch = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumSnowballTemperatureMismatch = std::max(
            maximumSnowballTemperatureMismatch, std::abs(snowballCachedColumns.surfaceTemperatureKelvin[cellIndex] -
                                                         snowballUncachedColumns.surfaceTemperatureKelvin[cellIndex]));
    }

    if (currentTest.verbose) {
        std::printf("  [columnClimate-cache-ocean] gyreSverdrups(1bar=%.2f, 3bar=%.2f [ref=%.2f], 0.4bar=%.2f) "
                    "hydrosphereBasalMismatch=%.3e thermalTwoMismatch=%.3e "
                    "snowball(warm=%.2f, frozen=%.3e, generation=%llu->%llu, mismatch=%.3e)\n",
                    initialGyreSverdrups, hydrosphereGyreSverdrups, uncachedHydrosphereGyreSverdrups,
                    thermalTwoGyreSverdrups, maximumHydrosphereBasalMismatch, maximumThermalTwoTemperatureMismatch,
                    warmGyreSverdrups, snowballCache.oceanCirculationField.peakGyreTransportSverdrups,
                    static_cast<unsigned long long>(warmWindGeneration),
                    static_cast<unsigned long long>(snowballCache.windGeneration), maximumSnowballTemperatureMismatch);
    }

    requireSimulationCondition(
        failures,
        hydrosphereCached.has_value() && hydrosphereUncached.has_value() && thermalTwoCached.has_value() &&
            thermalTwoUncached.has_value() && cache.windGeneration > generationAfterThermalOne &&
            cache.oceanWindGeneration == cache.windGeneration && hydrosphereCachedBasalFlux.size() == cellCount &&
            maximumHydrosphereBasalMismatch < 1.0e-12 &&
            std::abs(hydrosphereGyreSverdrups - initialGyreSverdrups) > 0.5 &&
            std::abs(hydrosphereGyreSverdrups - uncachedHydrosphereGyreSverdrups) <
                1.0e-2 * uncachedHydrosphereGyreSverdrups &&
            thermalTwoGyreSverdrups < hydrosphereGyreSverdrups * 0.80 && maximumThermalTwoTemperatureMismatch < 1.0e-10,
        "StepClimateTransferCache invalidates and recomputes ocean circulation across large pressure/temperature "
        "drift in both Hydrosphere #1 and Thermal #2, matching uncached evaluation");
    requireSimulationCondition(
        failures,
        warmThermal.has_value() && frozenThermalCached.has_value() && frozenThermalUncached.has_value() &&
            warmGyreSverdrups > 5.0 && snowballCache.windGeneration > warmWindGeneration &&
            snowballCache.windOceanSignature.openOceanCellCount == 0U &&
            snowballCache.oceanSignature.openOceanCellCount == 0U &&
            snowballCache.oceanCirculationField.peakGyreTransportSverdrups == 0.0 &&
            maximumSnowballTemperatureMismatch < 1.0e-10,
        "Snowball surfaceIceFraction 0 -> 1 invalidates cached wind and ocean in Thermal #2, yielding zero gyre "
        "transport under 100% pack ice and matching uncached evolution");
}

inline void verifyCondensateSubBoilingExpansionInvalidation(int& failures, core::WorkQueue& workQueue) {
    auto columns = buildOceanContinentCacheFixture(failures);
    if (!columns.grid) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    std::uint32_t initialSubBoilingCells = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        columns.basaltMassKilograms[cellIndex] =
            area * 7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        columns.felsicMassKilograms[cellIndex] = 0.0;
        columns.waterMassKilograms[cellIndex] = 0.0;
        const bool initialCoolCap = grid.cellDirections[cellIndex].coordinateY > 0.90;
        if (initialCoolCap) {
            ++initialSubBoilingCells;
            columns.waterMassKilograms[cellIndex] =
                area * 10.0 * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            setColumnSurfaceTemperature(columns, cellIndex, 295.0);
        } else {
            setColumnSurfaceTemperature(columns, cellIndex, 450.0);
        }
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    planetColumns::computeColumnIsostasy(columns);
    configureCacheFixtureAtmosphere(columns, 1.0e5, 40.0, 5.0e17);

    const time::PhysicalInterval hydrosphereInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e5 * chronology::secondsPerJulianYear)},
    };
    columnClimate::StepClimateTransferCache cache{};
    const auto hydrosphereOne = columnHydrosphere::evolveColumnHydrosphere(columns, hydrosphereInterval, {}, &workQueue,
                                                                           true, nullptr, nullptr, &cache);
    requireSimulationCondition(
        failures,
        hydrosphereOne.has_value() && cache.hasNormalizedPrecipitationWeights &&
            cache.precipitationSubBoilingCellCount == initialSubBoilingCells && initialSubBoilingCells > 0U &&
            initialSubBoilingCells * 10U < cellCount,
        "Hydrosphere #1 caches precipitation weights tagged with initial ~5% sub-boiling mask signature");

    // Expand sub-boiling mask from ~5% to ~60% (cool coordinateY > -0.20 down to 300 K) and add incremental condensate.
    constexpr double incrementalCondensateMass = 2.0e18;
    std::uint32_t expandedSubBoilingCells = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (grid.cellDirections[cellIndex].coordinateY > -0.20) {
            ++expandedSubBoilingCells;
            if (grid.cellDirections[cellIndex].coordinateY <= 0.90) {
                setColumnSurfaceTemperature(columns, cellIndex, 300.0);
            }
        }
    }
    columns.atmosphere.condensedSurfaceWaterMassKilograms = incrementalCondensateMass;

    auto hydrosphereTwoCachedColumns = columns;
    auto hydrosphereTwoUncachedColumns = columns;
    const auto hydrosphereTwoCached = columnHydrosphere::evolveColumnHydrosphere(
        hydrosphereTwoCachedColumns, hydrosphereInterval, {}, &workQueue, false, nullptr, nullptr, &cache);
    const auto hydrosphereTwoUncached = columnHydrosphere::evolveColumnHydrosphere(
        hydrosphereTwoUncachedColumns, hydrosphereInterval, {}, &workQueue, false, nullptr, nullptr, nullptr);

    double newlyCooledBandWaterCached = 0.0;
    double maximumWaterMismatch = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double coordinateY = grid.cellDirections[cellIndex].coordinateY;
        if (coordinateY > -0.20 && coordinateY <= 0.90) {
            newlyCooledBandWaterCached += hydrosphereTwoCachedColumns.waterMassKilograms[cellIndex];
        }
        maximumWaterMismatch =
            std::max(maximumWaterMismatch, std::abs(hydrosphereTwoCachedColumns.waterMassKilograms[cellIndex] -
                                                    hydrosphereTwoUncachedColumns.waterMassKilograms[cellIndex]));
    }

    if (currentTest.verbose) {
        std::printf("  [columnClimate-cache-condensate] subBoiling=%u->%u newlyCooledWater=%.3e (%.1f%%) "
                    "uncachedMismatch=%.3e\n",
                    initialSubBoilingCells, expandedSubBoilingCells, newlyCooledBandWaterCached,
                    100.0 * newlyCooledBandWaterCached / incrementalCondensateMass, maximumWaterMismatch);
    }

    requireSimulationCondition(
        failures,
        hydrosphereTwoCached.has_value() && hydrosphereTwoUncached.has_value() &&
            expandedSubBoilingCells * 2U > cellCount && newlyCooledBandWaterCached > 0.30 * incrementalCondensateMass &&
            maximumWaterMismatch < 1.0e-11 * incrementalCondensateMass,
        "Hydrosphere #2 invalidates cached precipitation weights when subBoilingMask expands (~5% -> ~60%), raining "
        "onto newly cooled columns identically to uncached moisture transport");
}

inline void verifyElevationAndVegetationWindCacheInvalidation(int& failures, core::WorkQueue& workQueue) {
    auto columns = buildOceanContinentCacheFixture(failures);
    if (!columns.grid) {
        return;
    }
    columns.parameters.enableBiosphere = true;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const time::PhysicalInterval shortThermalInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationYears *
                                                                     chronology::secondsPerJulianYear)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(100.0 * chronology::secondsPerJulianYear)},
    };

    columnClimate::StepClimateTransferCache cache{};
    const auto initialThermal =
        columnThermal::evolveColumnThermal(columns, shortThermalInterval, {}, &workQueue, &cache);
    requireSimulationCondition(failures, initialThermal.has_value() && cache.hasSurfaceWindField,
                               "Wind cache invalidation fixture populates StepClimateTransferCache");
    if (!initialThermal || !cache.hasSurfaceWindField) {
        return;
    }

    const double meanTemperature = cache.windMeanSurfaceTemperatureKelvin;
    const auto baseSignature = columnClimate::computeActiveOceanMaskSignature(columns, meanTemperature);
    const double basePressure = columns.atmosphere.surfacePressurePascals;

    // 1. Small sub-threshold elevation (+20 m) and vegetation (+0.01 kg C/m^2) perturbations keep cache valid.
    auto smallDeltaColumns = columns;
    std::uint32_t sampleContinentCell = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!(columns.waterMassKilograms[cellIndex] > 0.0)) {
            sampleContinentCell = cellIndex;
            smallDeltaColumns.elevationMeters[cellIndex] += 20.0;
            smallDeltaColumns.vegetationCarbonMassKilograms[cellIndex] += 0.01 * grid.cellAreasSquareMeters[cellIndex];
            break;
        }
    }
    const bool smallDeltaReusesWind = columnClimate::canReuseCachedSurfaceWind(&cache, smallDeltaColumns, baseSignature,
                                                                               meanTemperature, basePressure);

    // 2. Significant orographic uplift (+1,500 m) with unchanged ocean mask, temperature, and pressure invalidates.
    auto upliftedColumns = columns;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!(columns.waterMassKilograms[cellIndex] > 0.0) &&
            std::abs(grid.cellDirections[cellIndex].coordinateY) < 0.6) {
            upliftedColumns.elevationMeters[cellIndex] += 1'500.0;
        }
    }
    const bool upliftedReusesWind =
        columnClimate::canReuseCachedSurfaceWind(&cache, upliftedColumns, baseSignature, meanTemperature, basePressure);
    const std::uint64_t generationBeforeUplift = cache.windGeneration;
    auto upliftedCached = upliftedColumns;
    auto upliftedUncached = upliftedColumns;
    const auto upliftedCachedResult =
        columnThermal::evolveColumnThermal(upliftedCached, shortThermalInterval, {}, &workQueue, &cache);
    const auto upliftedUncachedResult =
        columnThermal::evolveColumnThermal(upliftedUncached, shortThermalInterval, {}, &workQueue, nullptr);
    double maximumUpliftTemperatureMismatch = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumUpliftTemperatureMismatch =
            std::max(maximumUpliftTemperatureMismatch, std::abs(upliftedCached.surfaceTemperatureKelvin[cellIndex] -
                                                                upliftedUncached.surfaceTemperatureKelvin[cellIndex]));
    }
    const std::uint64_t generationAfterUplift = cache.windGeneration;

    // 3. Significant biosphere greening (+4.0 kg C/m^2) with unchanged elevation/ocean/T/P invalidates wind cache.
    auto greenedColumns = upliftedCached;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!(greenedColumns.waterMassKilograms[cellIndex] > 0.0)) {
            greenedColumns.vegetationCarbonMassKilograms[cellIndex] += 4.0 * grid.cellAreasSquareMeters[cellIndex];
        }
    }
    const double postUpliftMeanTemperature = cache.windMeanSurfaceTemperatureKelvin;
    const auto postUpliftSignature =
        columnClimate::computeActiveOceanMaskSignature(greenedColumns, postUpliftMeanTemperature);
    const bool greenedReusesWind =
        columnClimate::canReuseCachedSurfaceWind(&cache, greenedColumns, postUpliftSignature, postUpliftMeanTemperature,
                                                 greenedColumns.atmosphere.surfacePressurePascals);
    auto greenedCached = greenedColumns;
    auto greenedUncached = greenedColumns;
    const auto greenedCachedResult =
        columnThermal::evolveColumnThermal(greenedCached, shortThermalInterval, {}, &workQueue, &cache);
    const auto greenedUncachedResult =
        columnThermal::evolveColumnThermal(greenedUncached, shortThermalInterval, {}, &workQueue, nullptr);
    double maximumGreeningTemperatureMismatch = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumGreeningTemperatureMismatch =
            std::max(maximumGreeningTemperatureMismatch, std::abs(greenedCached.surfaceTemperatureKelvin[cellIndex] -
                                                                  greenedUncached.surfaceTemperatureKelvin[cellIndex]));
    }

    requireSimulationCondition(
        failures,
        sampleContinentCell < cellCount && smallDeltaReusesWind && !upliftedReusesWind &&
            upliftedCachedResult.has_value() && upliftedUncachedResult.has_value() &&
            generationAfterUplift > generationBeforeUplift && maximumUpliftTemperatureMismatch < 1.0e-10 &&
            !greenedReusesWind && greenedCachedResult.has_value() && greenedUncachedResult.has_value() &&
            cache.windGeneration > generationAfterUplift && maximumGreeningTemperatureMismatch < 1.0e-10,
        "StepClimateTransferCache preserves wind cache on sub-threshold drift and invalidates on significant "
        "orographic uplift or terrestrial vegetation greening, matching uncached thermal evolution");
}

inline void verifyStepClimateTransferCacheInvalidation(int& failures) {
    core::WorkQueue workQueue(4U);
    verifyOceanDriftAndSeaIceInvalidation(failures, workQueue);
    verifyCondensateSubBoilingExpansionInvalidation(failures, workQueue);
    verifyElevationAndVegetationWindCacheInvalidation(failures, workQueue);
}

} // namespace derivean::simulation::test::columnClimateCacheDetail
