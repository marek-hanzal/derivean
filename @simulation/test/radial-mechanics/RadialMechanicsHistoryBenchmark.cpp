#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <span>
#include <thread>

namespace derivean::simulation::test {
namespace {

struct CoupledCheckpoint {
    double meanSurfaceRadiusMeters = 0.0;
    double reliefMeters = 0.0;
    double coreIronFraction = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double coreTemperatureKelvin = 0.0;
    double corePressureGigaPascals = 0.0;
};

CoupledCheckpoint summarizeCoupledState(const world::MaterialFields& fields,
                                        std::span<const thermodynamics::ThermodynamicState> states) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;

    double solidAngleSum = 0.0;
    double weightedRadius = 0.0;
    double weightedSurfaceTemp = 0.0;
    double minimumRadius = std::numeric_limits<double>::max();
    double maximumRadius = 0.0;

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        const double radius = fields.surfaceRadiusMeters[column];
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
        solidAngleSum += solidAngle;
        weightedRadius += solidAngle * radius;
        weightedSurfaceTemp += solidAngle * states[surfaceCell].temperatureKelvin;
        minimumRadius = std::min(minimumRadius, radius);
        maximumRadius = std::max(maximumRadius, radius);
    }

    double coreIron = 0.0;
    double coreMass = 0.0;
    for (const auto& entry : world::componentsAt(fields, 0U)) {
        coreMass += entry.kilograms;
        if (entry.component == thermodynamics::ironComponent) {
            coreIron += entry.kilograms;
        }
    }

    return CoupledCheckpoint{
        .meanSurfaceRadiusMeters = solidAngleSum > 0.0 ? (weightedRadius / solidAngleSum) : 0.0,
        .reliefMeters = maximumRadius - minimumRadius,
        .coreIronFraction = coreMass > 0.0 ? (coreIron / coreMass) : 0.0,
        .meanSurfaceTemperatureKelvin = solidAngleSum > 0.0 ? (weightedSurfaceTemp / solidAngleSum) : 0.0,
        .coreTemperatureKelvin = states[0].temperatureKelvin,
        .corePressureGigaPascals = states[0].pressurePascals * 1.0e-9,
    };
}

void printCoupledCheckpoint(const char* label, const CoupledCheckpoint& state, double stepMilliseconds) {
    std::printf("  %-10s | R_mean=%7.4f Mm | relief=%6.2f km | coreFe=%6.2f%% | T_surf=%6.2f K | "
                "T_core=%7.2f K | P_core=%6.1f GPa | %.2f ms\n",
                label, state.meanSurfaceRadiusMeters * 1.0e-6, state.reliefMeters * 1.0e-3,
                state.coreIronFraction * 100.0, state.meanSurfaceTemperatureKelvin, state.coreTemperatureKelvin,
                state.corePressureGigaPascals, stepMilliseconds);
}

} // namespace

// Explicit-only whole-planet Seed 42 (2,562 cols x 8 layers) coupled thermal + radial mechanics
// 0 -> 4.568 Gyr measurement at 0 yr, 1 Myr, 100 Myr, 1 Gyr, and 4.568 Gyr.
int runRadialMechanicsHistoryBenchmark() {
    int failures = 0;
    const std::size_t threadCount = std::max<std::size_t>(4U, std::thread::hardware_concurrency());
    core::WorkQueue workQueue{threadCount};

    planetInitialization::PlanetInitializationConfiguration initConfig{};
    initConfig.seed = 42U;
    initConfig.subdivisionLevel = 4U; // 2,562 cols x 8 layers
    initConfig.radialLayerCount = 8U;
    initConfig.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(initConfig, {}, &workQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 (2,562 cols) initializes");
    if (!initialized) {
        return failures;
    }

    constexpr std::uint64_t totalSteps = 4568U;
    auto currentTime = time::deepTimeBoundary(0U, totalSteps).value();
    world::MaterialFields currentFields = *initialized->matter->fields;
    std::vector<thermodynamics::ThermodynamicState> currentStates = initialized->material;

    std::printf("Seed 42 | 2,562 cols x 8 layers (%zu cells) | %zu threads | 4,568 x 1 Myr coupled history:\n",
                world::cellCount(currentFields), threadCount);
    printCoupledCheckpoint("0 yr", summarizeCoupledState(currentFields, currentStates), 0.0);

    double maximumSpeciesError = 0.0;
    double stepOneMs = 0.0;
    const auto startedAll = std::chrono::steady_clock::now();

    for (std::uint64_t step = 1U; step <= totalSteps; ++step) {
        const auto prepared = time::prepareDeepTimeSample(currentTime).value();
        const auto stepStart = std::chrono::steady_clock::now();
        auto thermal =
            thermalEvolution::evolveThermalState(currentFields, currentStates, prepared.physical, {}, &workQueue);
        requireSimulationCondition(failures, thermal.has_value(), "History thermal step succeeds");
        if (!thermal) {
            return failures;
        }
        auto radial =
            radialMechanics::evolveRadialMechanics(thermal->fields, thermal->states, prepared.physical, {}, &workQueue);
        const auto stepEnd = std::chrono::steady_clock::now();
        requireSimulationCondition(failures, radial.has_value(), "History radial step succeeds");
        if (!radial) {
            return failures;
        }
        const double stepMs = std::chrono::duration<double, std::milli>(stepEnd - stepStart).count();
        if (step == 1U) {
            stepOneMs = stepMs;
        }
        maximumSpeciesError = std::max(maximumSpeciesError, radial->ledger.maximumSpeciesMassRelativeError);
        currentFields = std::move(radial->fields);
        currentStates = std::move(radial->states);
        currentTime = prepared.after;

        if (step == 1U) {
            printCoupledCheckpoint("1 Myr", summarizeCoupledState(currentFields, currentStates), stepMs);
        } else if (step == 100U) {
            printCoupledCheckpoint("100 Myr", summarizeCoupledState(currentFields, currentStates), stepMs);
        } else if (step == 1000U) {
            printCoupledCheckpoint("1 Gyr", summarizeCoupledState(currentFields, currentStates), stepMs);
        } else if (step == totalSteps) {
            printCoupledCheckpoint("4.568 Gyr", summarizeCoupledState(currentFields, currentStates), stepMs);
        }
    }

    const double totalSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - startedAll).count();
    const double meanMs = (totalSeconds * 1000.0) / static_cast<double>(totalSteps);
    const double steadyMs = ((totalSeconds * 1000.0) - stepOneMs) / static_cast<double>(totalSteps - 1U);
    std::printf("  Timing: step1=%.2f ms | steady=%.2f ms/step | mean=%.2f ms/step | total=%.2f s | maxMassErr=%.3e\n",
                stepOneMs, steadyMs, meanMs, totalSeconds, maximumSpeciesError);
    return failures;
}

} // namespace derivean::simulation::test
