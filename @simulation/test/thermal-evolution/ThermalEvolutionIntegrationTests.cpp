#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"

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

    // Physical observables: surface cools & solidifies, equator warmer than poles, core stays hot.
    const auto afterSummary = summarizePlanetThermalState(firstRun->fields, firstRun->states);
    requireSimulationCondition(
        failures,
        initialSummary.areaWeightedMeanTemperatureKelvin > 1200.0 &&
            afterSummary.areaWeightedMeanTemperatureKelvin > 180.0 &&
            afterSummary.areaWeightedMeanTemperatureKelvin < 320.0,
        "1 Myr surface cools from magma-ocean temperatures to radiative equilibrium (~230-260 K)");
    requireSimulationCondition(failures, afterSummary.massWeightedMeltFraction < 1.0e-6,
                               "1 Myr surface completely solidifies (melt fraction ~ 0)");
    requireSimulationCondition(
        failures, afterSummary.equatorMeanTemperatureKelvin > afterSummary.poleMeanTemperatureKelvin + 30.0,
        "Equator surface temperature exceeds polar surface temperature by >30 K");
    requireSimulationCondition(failures, afterSummary.coreTemperatureKelvin > 5000.0,
                               "Deep core remains hot (>5000 K) after 1 Myr");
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
    double surfaceAtStepOne = 0.0;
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
        currentFields = std::move(evolved->fields);
        currentStates = std::move(evolved->states);
        currentTime = prepared.after;
        if (step == 0U) {
            surfaceAtStepOne =
                summarizePlanetThermalState(currentFields, currentStates).areaWeightedMeanTemperatureKelvin;
        }
    }

    const auto finalSummary = summarizePlanetThermalState(currentFields, currentStates);
    requireSimulationCondition(failures, finalSummary.massWeightedMeltFraction < 1.0e-6,
                               "Surface remains solid at 4.568 Gyr");
    requireSimulationCondition(failures, finalSummary.areaWeightedMeanTemperatureKelvin > surfaceAtStepOne + 10.0,
                               "Surface warms over 4.568 Gyr as Faint Young Sun brightens (Gough 1981)");
    requireSimulationCondition(
        failures, finalSummary.equatorMeanTemperatureKelvin > finalSummary.poleMeanTemperatureKelvin + 35.0,
        "Present-day equator remains >35 K warmer than poles");
    requireSimulationCondition(
        failures, finalSummary.coreTemperatureKelvin < initialCoreTemp && finalSummary.coreTemperatureKelvin > 3000.0,
        "Core cools secularly yet remains >3000 K at 4.568 Gyr");
    requireSimulationCondition(
        failures, cumulativeRadiogenic > 1.0e30 && cumulativeSolar > 1.0e32 && cumulativeRadiated > cumulativeSolar,
        "Cumulative energy fluxes reflect secular cooling plus solar & radiogenic power");

    if (currentTest.verbose) {
        std::printf("[thermal 642-col 64-step 4.568 Gyr] T_surf(step1)=%.2f K -> T_surf(4.568 Gyr)=%.2f K "
                    "(eq=%.2f K, pole=%.2f K) | T_core: %.1f K -> %.1f K\n",
                    surfaceAtStepOne, finalSummary.areaWeightedMeanTemperatureKelvin,
                    finalSummary.equatorMeanTemperatureKelvin, finalSummary.poleMeanTemperatureKelvin, initialCoreTemp,
                    finalSummary.coreTemperatureKelvin);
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

} // namespace

int runThermalEvolutionIntegrationTests() {
    int failures = 0;
    checkSingleMegayearStepAndReplayDeterminism(failures);
    checkFullHistoryEvolutionToPresent(failures);
    checkMediumGridMegayearStepBenchmark(failures);
    return failures;
}

} // namespace derivean::simulation::test
