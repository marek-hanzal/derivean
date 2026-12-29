#pragma once

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <expected>
#include <numbers>
#include <string>
#include <vector>

namespace derivean::simulation::test::rockCycle {

inline void configureColumnCrustAndThermalState(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                                double basaltThicknessMeters, double felsicThicknessMeters,
                                                double crustTemperatureKelvin,
                                                double surfaceTemperatureKelvin) noexcept {
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    columns.basaltMassKilograms[cellIndex] =
        basaltThicknessMeters * area * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    columns.felsicMassKilograms[cellIndex] =
        felsicThicknessMeters * area * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    columns.surfaceIronMassKilograms[cellIndex] = 0.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, cellIndex);
    columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.lithosphereThicknessMeters[cellIndex] = 80'000.0;
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const double specificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
        crustTemperatureKelvin, bulk.felsicMassFraction, bulk.ironMassFraction);
    columns.crustInternalEnergyJoules[cellIndex] = bulk.totalMassKilograms * specificEnthalpy;
    const auto thermalState =
        planetColumns::invertCrustSpecificEnthalpy(specificEnthalpy, bulk.felsicMassFraction, bulk.ironMassFraction);
    columns.crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
    columns.surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
}

inline void configureTemperateNitrogenCarbonDioxideAtmosphere(planetColumns::PlanetColumns& columns,
                                                              double carbonDioxidePressurePascals,
                                                              double nitrogenPressurePascals,
                                                              double referenceSurfaceTemperatureKelvin) noexcept {
    const double radius = columns.parameters.referenceRadiusMeters;
    const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = (carbonDioxidePressurePascals * surfaceArea) / gravity;
    columns.atmosphere.atmosphericNitrogenMassKilograms = (nitrogenPressurePascals * surfaceArea) / gravity;
    columns.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    columns.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(columns.atmosphere,
                                                                     referenceSurfaceTemperatureKelvin, 1200.0);
    columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, surfaceArea,
                                                    referenceSurfaceTemperatureKelvin);
}

[[nodiscard]] inline std::expected<planetColumns::PlanetColumns, std::string> buildBaseRockCyclePlanet(
    std::uint32_t subdivisionLevel, double initialSurfaceTemperatureKelvin, bool enableAtmosphere) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.initialPotentialTemperatureKelvin = 1200.0;
    parameters.enableAtmosphere = enableAtmosphere;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return initialized;
    }
    auto& columns = *initialized;
    for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
        configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 20'000.0, 400.0,
                                            initialSurfaceTemperatureKelvin);
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.0;
        columns.brittleDamage[cellIndex] = 0.0;
    }
    if (enableAtmosphere) {
        configureTemperateNitrogenCarbonDioxideAtmosphere(columns, 1'000.0, 100'000.0, initialSurfaceTemperatureKelvin);
    }
    planetColumns::computeColumnIsostasy(columns);
    return initialized;
}

[[nodiscard]] inline double sumVectorCompensated(const std::vector<double>& values) noexcept {
    world::CompensatedSum sum{};
    for (const double value : values) {
        world::accumulate(sum, value);
    }
    return world::combined(sum);
}

[[nodiscard]] inline bool bitwiseDoubleVectorsEqual(const std::vector<double>& left,
                                                    const std::vector<double>& right) noexcept {
    return left.size() == right.size() &&
           (left.empty() || std::memcmp(left.data(), right.data(), left.size() * sizeof(double)) == 0);
}

[[nodiscard]] inline bool bitwiseRockCycleArraysEqual(const planetColumns::PlanetColumns& left,
                                                      const planetColumns::PlanetColumns& right) noexcept {
    return bitwiseDoubleVectorsEqual(left.basaltMassKilograms, right.basaltMassKilograms) &&
           bitwiseDoubleVectorsEqual(left.felsicMassKilograms, right.felsicMassKilograms) &&
           bitwiseDoubleVectorsEqual(left.crustInternalEnergyJoules, right.crustInternalEnergyJoules) &&
           bitwiseDoubleVectorsEqual(left.elevationMeters, right.elevationMeters) &&
           bitwiseDoubleVectorsEqual(left.coarseSiliciclasticMassKilograms, right.coarseSiliciclasticMassKilograms) &&
           bitwiseDoubleVectorsEqual(left.fineSiliciclasticMassKilograms, right.fineSiliciclasticMassKilograms) &&
           bitwiseDoubleVectorsEqual(left.crustCarbonateCarbonDioxideMassKilograms,
                                     right.crustCarbonateCarbonDioxideMassKilograms) &&
           bitwiseDoubleVectorsEqual(left.evaporiteThicknessMeters, right.evaporiteThicknessMeters) &&
           bitwiseDoubleVectorsEqual(left.sedimentLithificationFraction, right.sedimentLithificationFraction) &&
           bitwiseDoubleVectorsEqual(left.maficVolcanicEdificeThicknessMeters,
                                     right.maficVolcanicEdificeThicknessMeters) &&
           bitwiseDoubleVectorsEqual(left.felsicVolcanicEdificeThicknessMeters,
                                     right.felsicVolcanicEdificeThicknessMeters) &&
           bitwiseDoubleVectorsEqual(left.glacialErosionDepthMeters, right.glacialErosionDepthMeters) &&
           bitwiseDoubleVectorsEqual(left.soilRegolithMassKilograms, right.soilRegolithMassKilograms) &&
           bitwiseDoubleVectorsEqual(left.vegetationCarbonMassKilograms, right.vegetationCarbonMassKilograms) &&
           bitwiseDoubleVectorsEqual(left.biogenicCarbonateCarbonDioxideMassKilograms,
                                     right.biogenicCarbonateCarbonDioxideMassKilograms);
}

} // namespace derivean::simulation::test::rockCycle
