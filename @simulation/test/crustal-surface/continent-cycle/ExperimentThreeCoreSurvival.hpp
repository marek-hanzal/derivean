#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/continent-cycle/ContinentCycleFixture.hpp"

#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test::continentCycle {

// Experiment 3 (Astra Chapter 9): Core Survival — Depleted Keel vs Undepleted Column Under Shear & Thermal Cycle.
// Verifies Jordan isopycnic elevation advantage, lower shear strain rate under equal stress, super-liquidus thermal
// erosion, and post-cooling survival retaining both keel thickness and shear resistance.
inline void runExperimentThreeCoreSurvivalKeelThermalCycle(int& failures) {
    planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
    planetConfiguration.seed = 42U;
    planetConfiguration.subdivisionLevel = 2U;
    planetConfiguration.radialLayerCount = 8U;
    planetConfiguration.potentialTemperatureKelvin = 1650.0;
    auto initialized = planetInitialization::initializePlanet(planetConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Experiment 3 planet initializes");
    if (!initialized) {
        return;
    }

    const auto& fields = *initialized->matter->fields;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const std::uint32_t mantleLevel = fields.grid->subdivisionLevel;
    const std::uint32_t surfaceLevel = crustalSurface::computeCrustalSurfaceSubdivisionLevel(mantleLevel);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);

    const std::vector<double> coolSkins(columnCount, 260.0);
    auto baseSurface = crustalSurface::initializeCrustalSurface(fields, initialized->material, laws, coolSkins);
    if (!baseSurface) {
        requireSimulationCondition(failures, false, "Experiment 3 base crustal surface initializes");
        return;
    }

    const auto setUpperShellTemperatures = [&](double surfaceShellKelvin, double mantleShellKelvin) {
        auto adjusted = initialized->material;
        const std::uint32_t surfaceLayer = fields.radialLayerCount - 1U;
        const std::uint32_t mantleLayer = fields.radialLayerCount - 2U;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            adjusted[world::columnCellIndex(column, surfaceLayer, fields.radialLayerCount)].temperatureKelvin =
                surfaceShellKelvin;
            adjusted[world::columnCellIndex(column, mantleLayer, fields.radialLayerCount)].temperatureKelvin =
                mantleShellKelvin;
        }
        return adjusted;
    };

    const auto cooledStates = setUpperShellTemperatures(1250.0, 3200.0);
    const auto moltenStates = setUpperShellTemperatures(2250.0, 3200.0);
    const std::vector<core::Vector3Double> zeroVelocities(columnCount, core::Vector3Double{0.0, 0.0, 0.0});
    const std::vector<double> upperViscosity(columnCount, 1.0e19);
    const std::vector<double> shearThickness(columnCount, 1.0e5);
    const std::vector<double> conductiveThickness(columnCount, 90000.0);
    const std::vector<double> columnYield(columnCount, 1.0e8);
    const std::vector<double> columnCreep(columnCount, 1.0e21);
    const std::vector<double> zeroMobility(columnCount, 0.0);
    const std::vector<double> zeroDynamicPressure(columnCount, 0.0);
    const crustalSurface::MantleColumnCouplingInputs baseMantleInputs{
        .basalVelocitiesMetersPerSecond = zeroVelocities,
        .upperMantleViscositiesPascalSeconds = upperViscosity,
        .basalShearThicknessesMeters = shearThickness,
        .conductiveCrustThicknessesMeters = conductiveThickness,
        .intactYieldStressPascals = columnYield,
        .lithosphereCreepViscositiesPascalSeconds = columnCreep,
        .surfaceFluidMobilityFactors = zeroMobility,
        .columnRadiatingSurfaceTemperaturesKelvin = coolSkins,
        .upperMantleDynamicPressurePascals = zeroDynamicPressure,
    };
    const crustalSurface::CrustalSurfaceConfiguration configuration{};

    auto splitSurface = *baseSurface;
    splitSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 0.0F);
    splitSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 30000.0F);
    splitSurface.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
    splitSurface.thermalLithosphereThicknessMeters.assign(cellCount, 90000.0F);
    splitSurface.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
    splitSurface.depletedMantleKeelThicknessMeters.assign(cellCount, 0.0F);
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        if (surfaceGrid.cellDirections[cell].coordinateZ > 0.0) {
            splitSurface.depletedMantleKeelThicknessMeters[cell] = 60000.0F;
        }
    }
    crustalSurface::ThinShellCellInputs splitThinShell{};
    std::vector<double> temperatures;
    std::vector<double> densities;
    std::vector<double> dynamicTopography;
    std::vector<double> thermalLithosphere;
    crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, cooledStates, lookup, baseMantleInputs,
                                            splitSurface, configuration, splitThinShell, temperatures, densities,
                                            dynamicTopography, thermalLithosphere);
    crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, densities, dynamicTopography, splitSurface);
    double northElevationSum = 0.0;
    double southElevationSum = 0.0;
    std::size_t northCount = 0U;
    std::size_t southCount = 0U;
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        if (surfaceGrid.cellDirections[cell].coordinateZ > 0.35) {
            northElevationSum += static_cast<double>(splitSurface.surfaceElevationMeters[cell]);
            ++northCount;
        } else if (surfaceGrid.cellDirections[cell].coordinateZ < -0.35) {
            southElevationSum += static_cast<double>(splitSurface.surfaceElevationMeters[cell]);
            ++southCount;
        }
    }
    const double jordanElevationDeltaMeters =
        (northElevationSum / static_cast<double>(northCount)) - (southElevationSum / static_cast<double>(southCount));

    std::vector<core::Vector3Double> shearedVelocities(columnCount, core::Vector3Double{0.0, 0.0, 0.0});
    const double shearSpeed = 0.06 / chronology::secondsPerJulianYear;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        shearedVelocities[column] = core::scaleVector(
            fields.grid->cellEastTangents[column], 2.0 * shearSpeed * fields.grid->cellDirections[column].coordinateZ);
    }
    auto shearedMantleInputs = baseMantleInputs;
    shearedMantleInputs.basalVelocitiesMetersPerSecond = shearedVelocities;

    const auto evaluateShearStrainRate = [&](float keelMeters) {
        auto plateState = *baseSurface;
        plateState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 30000.0F);
        plateState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
        plateState.depletedMantleKeelThicknessMeters.assign(cellCount, keelMeters);
        plateState.thermalLithosphereThicknessMeters.assign(cellCount, 90000.0F);
        plateState.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
        crustalSurface::ThinShellCellInputs thinShell{};
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, cooledStates, lookup,
                                                shearedMantleInputs, plateState, configuration, thinShell, temperatures,
                                                densities, dynamicTopography, thermalLithosphere);
        const auto solved = crustalSurface::solveViscoPlasticPlateMotion(surfaceGrid, thinShell, oneMillionYearsSeconds,
                                                                         configuration, plateState);
        double meanStrain = 0.0;
        if (solved) {
            for (float value : plateState.strainRateInvariantPerSecond) {
                meanStrain += static_cast<double>(value);
            }
            meanStrain /= static_cast<double>(cellCount);
        }
        return meanStrain;
    };
    const double undepletedMeanStrain = evaluateShearStrainRate(0.0F);
    const double depletedMeanStrain = evaluateShearStrainRate(60000.0F);

    auto cycleState = *baseSurface;
    cycleState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 30000.0F);
    cycleState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
    cycleState.depletedMantleKeelThicknessMeters.assign(cellCount, 60000.0F);
    cycleState.thermalLithosphereThicknessMeters.assign(cellCount, 4000.0F);
    cycleState.surfaceSkinTemperatureKelvin.assign(cellCount, 1400.0F);

    std::vector<double> moltenSurvival;
    crustalSurface::ThinShellCellInputs moltenThinShell{};
    crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, moltenStates, lookup, baseMantleInputs,
                                            cycleState, configuration, moltenThinShell, temperatures, densities,
                                            dynamicTopography, thermalLithosphere, nullptr, nullptr, nullptr, nullptr,
                                            nullptr, nullptr, &moltenSurvival);
    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> asthenosphere(cellCount, 1.0e19);
    const std::vector<double> zeroDynamic(cellCount, 0.0);
    const crustalSurface::StratigraphyEvolutionInputs hotCycleInputs{
        .surfaceGravityMetersPerSecondSquared = gravity,
        .lithosphereThicknessMeters = thermalLithosphere,
        .asthenosphereViscosityPascalSeconds = asthenosphere,
        .upperMantleTemperatureKelvin = temperatures,
        .upperMantleDensityKilogramsPerCubicMeter = densities,
        .dynamicTopographyMeters = zeroDynamic,
        .localThermalKeelSurvivalFactors = moltenSurvival,
    };
    static_cast<void>(crustalSurface::evolveCrustalStratigraphy(
        surfaceGrid, *mapping, lookup, hotCycleInputs, crustalSurface::depletedKeelThermalErosionTimescaleSeconds,
        configuration, cycleState));
    const double erodedKeelMeters = static_cast<double>(cycleState.depletedMantleKeelThicknessMeters[0]);

    cycleState.thermalLithosphereThicknessMeters.assign(cellCount, 90000.0F);
    cycleState.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
    std::vector<double> cooledSurvival;
    crustalSurface::ThinShellCellInputs cooledThinShell{};
    crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, cooledStates, lookup, baseMantleInputs,
                                            cycleState, configuration, cooledThinShell, temperatures, densities,
                                            dynamicTopography, thermalLithosphere, nullptr, nullptr, nullptr, nullptr,
                                            nullptr, nullptr, &cooledSurvival);
    const crustalSurface::StratigraphyEvolutionInputs coolCycleInputs{
        .surfaceGravityMetersPerSecondSquared = gravity,
        .lithosphereThicknessMeters = thermalLithosphere,
        .asthenosphereViscosityPascalSeconds = asthenosphere,
        .upperMantleTemperatureKelvin = temperatures,
        .upperMantleDensityKilogramsPerCubicMeter = densities,
        .dynamicTopographyMeters = zeroDynamic,
        .localThermalKeelSurvivalFactors = cooledSurvival,
    };
    static_cast<void>(crustalSurface::evolveCrustalStratigraphy(
        surfaceGrid, *mapping, lookup, coolCycleInputs, crustalSurface::depletedKeelThermalErosionTimescaleSeconds,
        configuration, cycleState));
    const double postCoolingKeelMeters = static_cast<double>(cycleState.depletedMantleKeelThicknessMeters[0]);
    const double survivingKeelStrain = evaluateShearStrainRate(static_cast<float>(postCoolingKeelMeters));

    if (currentTest.verbose) {
        std::printf("[Exp 3 Core Survival] jordanDelta=+%.1f m | strain(0km=%.3e vs 60km=%.3e vs postCycle=%.3e) | "
                    "keelCycle=60000->%.0f->%.0f m\n",
                    jordanElevationDeltaMeters, undepletedMeanStrain, depletedMeanStrain, survivingKeelStrain,
                    erodedKeelMeters, postCoolingKeelMeters);
    }

    const double expectedErodedMeters = 60000.0 * std::exp(-1.0);
    requireSimulationCondition(
        failures,
        jordanElevationDeltaMeters > 500.0 && undepletedMeanStrain > 0.0 &&
            depletedMeanStrain < 0.75 * undepletedMeanStrain &&
            std::abs(erodedKeelMeters - expectedErodedMeters) / expectedErodedMeters < 0.02 &&
            postCoolingKeelMeters > 0.85 * erodedKeelMeters && survivingKeelStrain < undepletedMeanStrain,
        "Experiment 3: depleted keel delivers > +500 m Jordan elevation, strictly lower shear strain rate, clean "
        "super-liquidus thermal erosion, and post-cooling core survival");
}

} // namespace derivean::simulation::test::continentCycle
