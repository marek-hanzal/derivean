// Cohesive planetary thermal evolution integration suite (423 lines): verifies 1 Myr replay determinism,
// 4.568 Gyr history, medium-grid steady-step benchmark, and 62.5 kyr half-step splitting invariance with radial
// settling.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace thermalEvolution;

struct SurfaceSummary {
    double areaWeightedMeanTemperatureKelvin = 0.0;
    double equatorMeanTemperatureKelvin = 0.0;
    double poleMeanTemperatureKelvin = 0.0;
    double massWeightedMeltFraction = 0.0;
    double coreTemperatureKelvin = 0.0;
};

SurfaceSummary summarizePlanetThermalState(const world::MaterialFields& fields,
                                           std::span<const thermodynamics::ThermodynamicState> states) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;

    double solidAngleSum = 0.0;
    double temperatureSum = 0.0;
    double equatorSolidAngleSum = 0.0;
    double equatorTemperatureSum = 0.0;
    double poleSolidAngleSum = 0.0;
    double poleTemperatureSum = 0.0;
    double surfaceMassSum = 0.0;
    double surfaceLiquidMassSum = 0.0;

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        const double temperature = states[surfaceCell].temperatureKelvin;
        const double latitude = std::asin(std::clamp(grid.cellDirections[column].coordinateY, -1.0, 1.0));

        solidAngleSum += solidAngle;
        temperatureSum += solidAngle * temperature;
        if (std::abs(latitude) < 0.25) {
            equatorSolidAngleSum += solidAngle;
            equatorTemperatureSum += solidAngle * temperature;
        } else if (std::abs(latitude) > 1.2) {
            poleSolidAngleSum += solidAngle;
            poleTemperatureSum += solidAngle * temperature;
        }
        for (const auto& component : states[surfaceCell].components) {
            surfaceMassSum += component.solidMassKilograms + component.liquidMassKilograms;
            surfaceLiquidMassSum += component.liquidMassKilograms;
        }
    }

    return SurfaceSummary{
        .areaWeightedMeanTemperatureKelvin = solidAngleSum > 0.0 ? (temperatureSum / solidAngleSum) : 0.0,
        .equatorMeanTemperatureKelvin =
            equatorSolidAngleSum > 0.0 ? (equatorTemperatureSum / equatorSolidAngleSum) : 0.0,
        .poleMeanTemperatureKelvin = poleSolidAngleSum > 0.0 ? (poleTemperatureSum / poleSolidAngleSum) : 0.0,
        .massWeightedMeltFraction = surfaceMassSum > 0.0 ? (surfaceLiquidMassSum / surfaceMassSum) : 0.0,
        .coreTemperatureKelvin = states[0].temperatureKelvin,
    };
}

void checkSingleMegayearStepAndReplayDeterminism(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 3U; // 642 columns x 8 layers
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "642-col planet initializes cleanly");
    if (!initialized) {
        return;
    }

    const auto initialSummary = summarizePlanetThermalState(*initialized->matter->fields, initialized->material);
    const time::PhysicalInterval oneMegayear{
        time::ExactSeconds{0},
        time::ExactSeconds{static_cast<std::int64_t>(1'000'000.0 * chronology::secondsPerJulianYear)}};

    const auto firstRun = evolveThermalState(*initialized->matter->fields, initialized->material, oneMegayear);
    const auto secondRun = evolveThermalState(*initialized->matter->fields, initialized->material, oneMegayear);
    requireSimulationCondition(failures, firstRun.has_value() && secondRun.has_value(),
                               "1 Myr thermal cooling step succeeds on 642-col planet");
    if (!firstRun || !secondRun) {
        return;
    }

    // Exact bitwise replay determinism across independent runs.
    const bool bitwiseIdentical =
        firstRun->fields.internalEnergyJoules.size() == secondRun->fields.internalEnergyJoules.size() &&
        std::memcmp(firstRun->fields.internalEnergyJoules.data(), secondRun->fields.internalEnergyJoules.data(),
                    firstRun->fields.internalEnergyJoules.size() * sizeof(double)) == 0 &&
        firstRun->ledger.radiatedEnergyOutputJoules == secondRun->ledger.radiatedEnergyOutputJoules &&
        firstRun->ledger.solarEnergyInputJoules == secondRun->ledger.solarEnergyInputJoules &&
        firstRun->ledger.radiogenicEnergyInputJoules == secondRun->ledger.radiogenicEnergyInputJoules;
    requireSimulationCondition(failures, bitwiseIdentical, "1 Myr thermal step is bitwise deterministic on replay");

    // Exact mass conservation.
    requireSimulationCondition(failures, firstRun->fields.components == initialized->matter->fields->components,
                               "1 Myr thermal step preserves every component mass bitwise");

    // Exact energy conservation (< 1e-10 relative residual).
    const double energyScale =
        std::max(std::abs(firstRun->ledger.netInternalEnergyChangeJoules), firstRun->ledger.radiatedEnergyOutputJoules);
    requireSimulationCondition(failures, std::abs(firstRun->ledger.balanceResidualJoules) < 1.0e-10 * energyScale,
                               "1 Myr step energy balance relative error < 1e-10");
    requireSimulationCondition(failures,
                               std::abs(firstRun->ledger.internalConductionResidualJoules) < 1.0e-12 * energyScale,
                               "1 Myr step internal conduction sums to 0 J within 1e-12");

    // Physical observables: surface radiates through a growing Stefan conductive lid instead of flash-freezing
    // the entire 95.6 km outer shell to 260 K in 90 kyr. At 1 Myr, radiating skin cools to ~250 K with >30 K
    // equator-to-pole contrast while the 95.6 km bulk lithosphere stays warm below rheological lock-up (~1500-1700 K).
    const auto afterSummary = summarizePlanetThermalState(firstRun->fields, firstRun->states);
    requireSimulationCondition(failures,
                               initialSummary.areaWeightedMeanTemperatureKelvin > 1800.0 &&
                                   afterSummary.areaWeightedMeanTemperatureKelvin <
                                       initialSummary.areaWeightedMeanTemperatureKelvin - 250.0 &&
                                   afterSummary.areaWeightedMeanTemperatureKelvin > 1200.0,
                               "1 Myr bulk 95.6 km lithosphere cools below lock-up without flash-freezing to 260 K");
    requireSimulationCondition(failures,
                               firstRun->ledger.meanSurfaceSkinTemperatureKelvin > 180.0 &&
                                   firstRun->ledger.meanSurfaceSkinTemperatureKelvin < 320.0,
                               "1 Myr radiating outer surface skin cools to radiative equilibrium (~230-260 K)");
    requireSimulationCondition(failures, afterSummary.massWeightedMeltFraction < 0.35,
                               "1 Myr outer shell freezes below rheological crystal lock-up (< 0.35)");
    requireSimulationCondition(failures,
                               firstRun->ledger.equatorSurfaceSkinTemperatureKelvin >
                                   firstRun->ledger.poleSurfaceSkinTemperatureKelvin + 30.0,
                               "Equator surface skin temperature exceeds polar surface skin temperature by >30 K");
    requireSimulationCondition(failures,
                               firstRun->ledger.meanSurfaceConductiveHeatFluxWattsPerSquareMeter > 0.1 &&
                                   firstRun->ledger.meanSurfaceConductiveHeatFluxWattsPerSquareMeter < 2.5,
                               "1 Myr conductive geothermal heat flux matches half-space cooling scale (~0.5-1 W/m^2)");
    requireSimulationCondition(failures, afterSummary.coreTemperatureKelvin > 5000.0,
                               "Deep core remains hot (>5000 K) after 1 Myr");

    // Verify 90 kyr step does NOT flash-freeze the 95.6 km outer shell to 260 K (A7 regression check).
    const time::PhysicalInterval ninetyKiloyears{
        time::ExactSeconds{0},
        time::ExactSeconds{static_cast<std::int64_t>(90'000.0 * chronology::secondsPerJulianYear)}};
    const auto ninetyKiloyearRun =
        evolveThermalState(*initialized->matter->fields, initialized->material, ninetyKiloyears);
    requireSimulationCondition(failures, ninetyKiloyearRun.has_value(), "90 kyr magma-ocean cooling step succeeds");
    if (ninetyKiloyearRun) {
        const auto ninetySummary = summarizePlanetThermalState(ninetyKiloyearRun->fields, ninetyKiloyearRun->states);
        requireSimulationCondition(failures, ninetySummary.areaWeightedMeanTemperatureKelvin > 1400.0,
                                   "90 kyr magma-ocean outer shell does NOT flash-freeze to 260 K (A7 fixed)");
    }
}

void checkFullHistoryEvolutionToPresent(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 3U; // 642 columns x 8 layers
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "642-col planet initializes for 4.568 Gyr run");
    if (!initialized) {
        return;
    }

    constexpr std::uint64_t stepCount = 64U;
    auto currentTime = time::deepTimeBoundary(0U, stepCount).value();
    world::MaterialFields currentFields = *initialized->matter->fields;
    std::vector<thermodynamics::ThermodynamicState> currentStates = initialized->material;

    const double initialCoreTemp = currentStates[0].temperatureKelvin;
    double skinTemperatureAtStepOne = 0.0;
    double finalSkinTemperature = 0.0;
    double finalEquatorSkinTemperature = 0.0;
    double finalPoleSkinTemperature = 0.0;
    double finalSurfaceHeatFlux = 0.0;
    double cumulativeRadiated = 0.0;
    double cumulativeSolar = 0.0;
    double cumulativeRadiogenic = 0.0;

    for (std::uint64_t step = 0U; step < stepCount; ++step) {
        const auto prepared = time::prepareDeepTimeSample(currentTime).value();
        auto evolved = evolveThermalState(currentFields, currentStates, prepared.physical);
        requireSimulationCondition(failures, evolved.has_value(), "Deep Time step succeeds across 0 -> 4.568 Gyr");
        if (!evolved) {
            return;
        }
        cumulativeRadiated += evolved->ledger.radiatedEnergyOutputJoules;
        cumulativeSolar += evolved->ledger.solarEnergyInputJoules;
        cumulativeRadiogenic += evolved->ledger.radiogenicEnergyInputJoules;
        if (step == 0U) {
            skinTemperatureAtStepOne = evolved->ledger.meanSurfaceSkinTemperatureKelvin;
        }
        finalSkinTemperature = evolved->ledger.meanSurfaceSkinTemperatureKelvin;
        finalEquatorSkinTemperature = evolved->ledger.equatorSurfaceSkinTemperatureKelvin;
        finalPoleSkinTemperature = evolved->ledger.poleSurfaceSkinTemperatureKelvin;
        finalSurfaceHeatFlux = evolved->ledger.meanSurfaceConductiveHeatFluxWattsPerSquareMeter;
        currentFields = std::move(evolved->fields);
        currentStates = std::move(evolved->states);
        currentTime = prepared.after;
    }

    const auto finalSummary = summarizePlanetThermalState(currentFields, currentStates);
    // At 4.568 Gyr, bulk 95.6 km lithosphere (~705 K) is 100% solid silicate/iron (only trace 0.1 wt% elemental sulfur
    // with T_melt = 388.36 K is molten inside the deep crustal bulk layer while outer radiating skin is ~275 K).
    double finalRefractoryLiquidMass = 0.0;
    double finalRefractoryTotalMass = 0.0;
    for (std::uint32_t column = 0U; column < currentFields.grid->totalCellCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, currentFields.radialLayerCount);
        for (const auto& component : currentStates[surfaceCell].components) {
            if (component.component != thermodynamics::sulfurComponent) {
                finalRefractoryTotalMass += component.solidMassKilograms + component.liquidMassKilograms;
                finalRefractoryLiquidMass += component.liquidMassKilograms;
            }
        }
    }
    const double refractoryMeltFraction =
        finalRefractoryTotalMass > 0.0 ? (finalRefractoryLiquidMass / finalRefractoryTotalMass) : 0.0;
    requireSimulationCondition(failures,
                               refractoryMeltFraction < 1.0e-6 && finalSummary.massWeightedMeltFraction < 0.002,
                               "Refractory silicate/iron surface remains 100% solid at 4.568 Gyr");
    requireSimulationCondition(failures, finalSkinTemperature > skinTemperatureAtStepOne + 10.0,
                               "Surface skin warms over 4.568 Gyr as Faint Young Sun brightens (Gough 1981)");
    requireSimulationCondition(failures, finalEquatorSkinTemperature > finalPoleSkinTemperature + 35.0,
                               "Present-day equator skin remains >35 K warmer than poles");
    requireSimulationCondition(failures, finalSurfaceHeatFlux > 0.01 && finalSurfaceHeatFlux < 0.25,
                               "Mature 4.568 Gyr surface conductive heat flux lies in realistic Earth range");
    requireSimulationCondition(
        failures, finalSummary.coreTemperatureKelvin < initialCoreTemp && finalSummary.coreTemperatureKelvin > 3000.0,
        "Core cools secularly yet remains >3000 K at 4.568 Gyr");
    requireSimulationCondition(
        failures, cumulativeRadiogenic > 1.0e30 && cumulativeSolar > 1.0e32 && cumulativeRadiated > cumulativeSolar,
        "Cumulative energy fluxes reflect secular cooling plus solar & radiogenic power");

    if (currentTest.verbose) {
        std::printf("[thermal 642-col 64-step 4.568 Gyr] T_skin(step1)=%.2f K -> T_skin(4.568 Gyr)=%.2f K "
                    "(eq=%.2f K, pole=%.2f K) | T_lith=%.1f K | q_surf=%.4f W/m^2 | T_core: %.1f K -> %.1f K\n",
                    skinTemperatureAtStepOne, finalSkinTemperature, finalEquatorSkinTemperature,
                    finalPoleSkinTemperature, finalSummary.areaWeightedMeanTemperatureKelvin, finalSurfaceHeatFlux,
                    initialCoreTemp, finalSummary.coreTemperatureKelvin);
    }
}

void checkMediumGridMegayearStepBenchmark(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 4U; // 2,562 columns x 8 layers = 20,497 cells
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "2,562-col planet initializes cleanly");
    if (!initialized) {
        return;
    }

    const time::ExactSeconds oneMegayearSeconds{
        static_cast<std::int64_t>(1'000'000.0 * chronology::secondsPerJulianYear)};
    const auto firstStepStart = std::chrono::steady_clock::now();
    const auto stepOne = evolveThermalState(*initialized->matter->fields, initialized->material,
                                            {time::ExactSeconds{0}, oneMegayearSeconds});
    const auto firstStepEnd = std::chrono::steady_clock::now();
    requireSimulationCondition(failures, stepOne.has_value(), "2,562-col step 1 (1 Myr) succeeds");
    if (!stepOne) {
        return;
    }

    const auto secondStepStart = std::chrono::steady_clock::now();
    const auto stepTwo = evolveThermalState(stepOne->fields, stepOne->states, {oneMegayearSeconds, oneMegayearSeconds});
    const auto secondStepEnd = std::chrono::steady_clock::now();
    requireSimulationCondition(failures, stepTwo.has_value(), "2,562-col step 2 (1 Myr steady) succeeds");
    if (!stepTwo) {
        return;
    }
    requireSimulationCondition(failures, stepTwo->ledger.substepCount == 1U,
                               "Steady-regime 1 Myr step completes in exactly 1 implicit substep");

    const double firstStepMilliseconds =
        std::chrono::duration<double, std::milli>(firstStepEnd - firstStepStart).count();
    const double secondStepMilliseconds =
        std::chrono::duration<double, std::milli>(secondStepEnd - secondStepStart).count();
    if (currentTest.verbose) {
        std::printf("[thermal 2562-col x 8] step1: %.2f ms (substeps=%u, newton=%u, pcg=%u) | "
                    "step2: %.2f ms (substeps=%u, newton=%u, pcg=%u) | projected 4568 steps: %.1f s\n",
                    firstStepMilliseconds, stepOne->ledger.substepCount, stepOne->ledger.totalNewtonIterations,
                    stepOne->ledger.totalLinearIterations, secondStepMilliseconds, stepTwo->ledger.substepCount,
                    stepTwo->ledger.totalNewtonIterations, stepTwo->ledger.totalLinearIterations,
                    (firstStepMilliseconds + 4567.0 * secondStepMilliseconds) * 1.0e-3);
    }
}

void checkHalfStepSplittingInvarianceWithRadialMechanics(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 3U;

    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Seed 42 L=3 planet initializes for half-step splitting probe");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto thermalConfiguration = makeDefaultThermalStepConfiguration();
    const auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();

    const std::int64_t fullStepSeconds = static_cast<std::int64_t>(125'000.0 * chronology::secondsPerJulianYear);
    const std::int64_t halfStepSeconds = fullStepSeconds / 2;
    const std::int64_t quarterStepSeconds = halfStepSeconds / 2;
    const time::PhysicalInterval singleHalfInterval{time::ExactSeconds{0}, time::ExactSeconds{halfStepSeconds}};
    const time::PhysicalInterval splitFirstQuarter{time::ExactSeconds{0}, time::ExactSeconds{quarterStepSeconds}};
    const time::PhysicalInterval splitSecondQuarter{time::ExactSeconds{quarterStepSeconds},
                                                    time::ExactSeconds{halfStepSeconds - quarterStepSeconds}};
    const time::PhysicalInterval radialInterval{time::ExactSeconds{0}, time::ExactSeconds{fullStepSeconds}};

    const auto singleThermal = evolveThermalState(*initialized->matter->fields, initialized->material,
                                                  singleHalfInterval, laws, thermalConfiguration);
    requireSimulationCondition(failures, singleThermal.has_value(), "Single 62.5 kyr thermal half-step succeeds");
    if (!singleThermal) {
        return;
    }
    const auto splitFirstThermal = evolveThermalState(*initialized->matter->fields, initialized->material,
                                                      splitFirstQuarter, laws, thermalConfiguration);
    requireSimulationCondition(failures, splitFirstThermal.has_value(),
                               "First 31.25 kyr thermal quarter-step succeeds");
    if (!splitFirstThermal) {
        return;
    }
    const auto splitSecondThermal = evolveThermalState(splitFirstThermal->fields, splitFirstThermal->states,
                                                       splitSecondQuarter, laws, thermalConfiguration);
    requireSimulationCondition(failures, splitSecondThermal.has_value(),
                               "Second 31.25 kyr thermal quarter-step succeeds");
    if (!splitSecondThermal) {
        return;
    }

    const auto singleRadial = radialMechanics::evolveRadialMechanics(singleThermal->fields, singleThermal->states,
                                                                     radialInterval, laws, radialConfiguration);
    const auto splitRadial = radialMechanics::evolveRadialMechanics(
        splitSecondThermal->fields, splitSecondThermal->states, radialInterval, laws, radialConfiguration);
    requireSimulationCondition(failures, singleRadial.has_value() && splitRadial.has_value(),
                               "125 kyr radial mechanics succeeds after single and split thermal half-steps");
    if (!singleRadial || !splitRadial) {
        return;
    }

    const auto computeArithmeticTopLayerMeanKelvin = [](const world::MaterialFields& fields,
                                                        std::span<const thermodynamics::ThermodynamicState> states) {
        const std::uint32_t columnCount = fields.grid->totalCellCount;
        double sumKelvin = 0.0;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            sumKelvin += states[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
        }
        return columnCount > 0U ? (sumKelvin / static_cast<double>(columnCount)) : 0.0;
    };

    const double singleTopAfterThermal =
        computeArithmeticTopLayerMeanKelvin(singleThermal->fields, singleThermal->states);
    const double splitTopAfterThermal =
        computeArithmeticTopLayerMeanKelvin(splitSecondThermal->fields, splitSecondThermal->states);
    const double singleTopAfterRadial = computeArithmeticTopLayerMeanKelvin(singleRadial->fields, singleRadial->states);
    const double splitTopAfterRadial = computeArithmeticTopLayerMeanKelvin(splitRadial->fields, splitRadial->states);
    const double thermalDifferenceKelvin = std::abs(singleTopAfterThermal - splitTopAfterThermal);
    const double radialDifferenceKelvin = std::abs(singleTopAfterRadial - splitTopAfterRadial);

    const auto computeRelativeEnergyError = [](const ThermalEnergyLedger& ledger) {
        const double scale = std::max({std::abs(ledger.netInternalEnergyChangeJoules),
                                       ledger.radiatedEnergyOutputJoules, ledger.tidalEnergyInputJoules, 1.0});
        return std::abs(ledger.balanceResidualJoules) / scale;
    };
    const double singleEnergyError = computeRelativeEnergyError(singleThermal->ledger);
    const double splitFirstEnergyError = computeRelativeEnergyError(splitFirstThermal->ledger);
    const double splitSecondEnergyError = computeRelativeEnergyError(splitSecondThermal->ledger);
    const double maximumEnergyError = std::max({singleEnergyError, splitFirstEnergyError, splitSecondEnergyError});

    std::printf("  [thermal half-step split L=3 62.5 kyr] substeps=%u vs %u+%u | T_top(thermal)=%.2f vs %.2f K "
                "(dT=%.2f K) | T_top(radial)=%.2f vs %.2f K (dT=%.2f K) | maxEnergyRelErr=%.3e\n",
                singleThermal->ledger.substepCount, splitFirstThermal->ledger.substepCount,
                splitSecondThermal->ledger.substepCount, singleTopAfterThermal, splitTopAfterThermal,
                thermalDifferenceKelvin, singleTopAfterRadial, splitTopAfterRadial, radialDifferenceKelvin,
                maximumEnergyError);

    requireSimulationCondition(
        failures, radialDifferenceKelvin < 10.0,
        "Splitting 62.5 kyr thermal half-step into 2 x 31.25 kyr changes post-radial top-layer temperature by < 10 K");
    requireSimulationCondition(failures, maximumEnergyError < 1.0e-12,
                               "Single and split 62.5 kyr thermal half-steps conserve energy within 1e-12");
}

} // namespace

int runThermalEvolutionIntegrationTests() {
    int failures = 0;
    checkSingleMegayearStepAndReplayDeterminism(failures);
    checkFullHistoryEvolutionToPresent(failures);
    checkMediumGridMegayearStepBenchmark(failures);
    checkHalfStepSplittingInvarianceWithRadialMechanics(failures);
    return failures;
}

} // namespace derivean::simulation::test
