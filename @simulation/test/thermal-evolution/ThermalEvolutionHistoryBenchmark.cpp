#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <span>

namespace derivean::simulation::test {
namespace {

struct HistorySummary {
    double meanSurfaceTemperatureKelvin = 0.0;
    double equatorTemperatureKelvin = 0.0;
    double poleTemperatureKelvin = 0.0;
    double surfaceMeltFraction = 0.0;
    double coreTemperatureKelvin = 0.0;
};

HistorySummary readHistorySummary(const world::MaterialFields& fields,
                                  std::span<const thermodynamics::ThermodynamicState> states) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;

    double totalSolidAngle = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double equatorSolidAngle = 0.0;
    double equatorWeightedTemperature = 0.0;
    double poleSolidAngle = 0.0;
    double poleWeightedTemperature = 0.0;
    double totalSurfaceMass = 0.0;
    double liquidSurfaceMass = 0.0;

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, layerCount);
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        const double temperature = states[surfaceCell].temperatureKelvin;
        const double latitude = std::asin(std::clamp(grid.cellDirections[columnIndex].coordinateY, -1.0, 1.0));

        totalSolidAngle += solidAngle;
        weightedSurfaceTemperature += solidAngle * temperature;
        if (std::abs(latitude) < 0.25) {
            equatorSolidAngle += solidAngle;
            equatorWeightedTemperature += solidAngle * temperature;
        } else if (std::abs(latitude) > 1.2) {
            poleSolidAngle += solidAngle;
            poleWeightedTemperature += solidAngle * temperature;
        }
        for (const auto& component : states[surfaceCell].components) {
            totalSurfaceMass += component.solidMassKilograms + component.liquidMassKilograms;
            liquidSurfaceMass += component.liquidMassKilograms;
        }
    }

    return HistorySummary{
        .meanSurfaceTemperatureKelvin = totalSolidAngle > 0.0 ? (weightedSurfaceTemperature / totalSolidAngle) : 0.0,
        .equatorTemperatureKelvin = equatorSolidAngle > 0.0 ? (equatorWeightedTemperature / equatorSolidAngle) : 0.0,
        .poleTemperatureKelvin = poleSolidAngle > 0.0 ? (poleWeightedTemperature / poleSolidAngle) : 0.0,
        .surfaceMeltFraction = totalSurfaceMass > 0.0 ? (liquidSurfaceMass / totalSurfaceMass) : 0.0,
        .coreTemperatureKelvin = states[0].temperatureKelvin,
    };
}

void printCheckpoint(const char* label, const HistorySummary& summary, double relativeResidual) {
    std::printf("  %-10s | mean=%6.2f K | eq=%6.2f K | pole=%6.2f K | core=%7.2f K | melt=%.6f | relRes=%.3e\n", label,
                summary.meanSurfaceTemperatureKelvin, summary.equatorTemperatureKelvin, summary.poleTemperatureKelvin,
                summary.coreTemperatureKelvin, summary.surfaceMeltFraction, relativeResidual);
}

} // namespace

// Explicit-only whole-planet Seed 42 (2,562 cols x 8 layers) 0 -> 4.568 Gyr (4,568 x 1 Myr) measurement.
int runThermalEvolutionHistoryBenchmark() {
    int failures = 0;
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 4U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 (2,562 cols) initializes");
    if (!initialized) {
        return failures;
    }

    constexpr std::uint64_t totalSteps = 4568U;
    auto currentTime = time::deepTimeBoundary(0U, totalSteps).value();
    world::MaterialFields currentFields = *initialized->matter->fields;
    std::vector<thermodynamics::ThermodynamicState> currentStates = initialized->material;

    std::printf("Seed 42 | 2,562 cols x 8 layers (%zu cells) | 4,568 x 1 Myr thermal history:\n",
                world::cellCount(currentFields));
    printCheckpoint("0 yr", readHistorySummary(currentFields, currentStates), 0.0);

    double maximumRelativeBalanceResidual = 0.0;
    double maximumAbsoluteBalanceResidualJoules = 0.0;
    double stepOneMilliseconds = 0.0;
    const auto startedAll = std::chrono::steady_clock::now();

    for (std::uint64_t step = 1U; step <= totalSteps; ++step) {
        const auto prepared = time::prepareDeepTimeSample(currentTime).value();
        const auto stepStart = std::chrono::steady_clock::now();
        auto evolved = thermalEvolution::evolveThermalState(currentFields, currentStates, prepared.physical);
        const auto stepEnd = std::chrono::steady_clock::now();
        requireSimulationCondition(failures, evolved.has_value(), "History step succeeds");
        if (!evolved) {
            return failures;
        }
        if (step == 1U) {
            stepOneMilliseconds = std::chrono::duration<double, std::milli>(stepEnd - stepStart).count();
        }
        const double energyScale =
            std::max({std::abs(evolved->ledger.netInternalEnergyChangeJoules),
                      evolved->ledger.radiatedEnergyOutputJoules, evolved->ledger.solarEnergyInputJoules, 1.0});
        const double relativeResidual = std::abs(evolved->ledger.balanceResidualJoules) / energyScale;
        maximumRelativeBalanceResidual = std::max(maximumRelativeBalanceResidual, relativeResidual);
        maximumAbsoluteBalanceResidualJoules =
            std::max(maximumAbsoluteBalanceResidualJoules, std::abs(evolved->ledger.balanceResidualJoules));

        currentFields = std::move(evolved->fields);
        currentStates = std::move(evolved->states);
        currentTime = prepared.after;

        if (step == 1U) {
            printCheckpoint("1 Myr", readHistorySummary(currentFields, currentStates), relativeResidual);
        } else if (step == 100U) {
            printCheckpoint("100 Myr", readHistorySummary(currentFields, currentStates), relativeResidual);
        } else if (step == 1000U) {
            printCheckpoint("1 Gyr", readHistorySummary(currentFields, currentStates), relativeResidual);
        } else if (step == totalSteps) {
            printCheckpoint("4.568 Gyr", readHistorySummary(currentFields, currentStates), relativeResidual);
        }
    }

    const double totalSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - startedAll).count();
    const double meanMillisecondsPerStep = (totalSeconds * 1000.0) / static_cast<double>(totalSteps);
    const double steadyMillisecondsPerStep =
        ((totalSeconds * 1000.0) - stepOneMilliseconds) / static_cast<double>(totalSteps - 1U);
    std::printf("  Timing: step1=%.2f ms | steady=%.2f ms/step | mean=%.2f ms/step | total=%.2f s\n",
                stepOneMilliseconds, steadyMillisecondsPerStep, meanMillisecondsPerStep, totalSeconds);
    std::printf("  Energy balance max over 4,568 steps: abs=%.3e J | rel=%.3e\n", maximumAbsoluteBalanceResidualJoules,
                maximumRelativeBalanceResidual);
    return failures;
}

} // namespace derivean::simulation::test
