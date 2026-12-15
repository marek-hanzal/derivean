#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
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

struct TectonicHistoryCheckpoint {
    double meanSurfaceRadiusMeters = 0.0;
    double reliefMeters = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double peakSurfaceTemperatureKelvin = 0.0;
    double surfaceMeltFraction = 0.0;
    double coreZoneIronFraction = 0.0;
    double coreTemperatureKelvin = 0.0;
    double mantleMeanTemperatureKelvin = 0.0;
    std::uint32_t thrustFaultCount = 0U;
    std::uint32_t normalFaultCount = 0U;
    std::uint32_t strikeSlipFaultCount = 0U;
    std::uint32_t activeVolcanicCount = 0U;
    double cumulativeVolcanicMassKilograms = 0.0;
    double convectiveHeatTransportTerawatts = 0.0;
};

[[nodiscard]] TectonicHistoryCheckpoint summarizeTectonicHistoryState(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const crustalTectonics::TectonicsLedger& ledger, double cumulativeVolcanicMassKilograms) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;

    double solidAngleSum = 0.0;
    double weightedRadius = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double minimumRadius = std::numeric_limits<double>::max();
    double maximumRadius = 0.0;
    double peakSurfaceTemperature = 0.0;
    double surfaceMassSum = 0.0;
    double surfaceLiquidMassSum = 0.0;

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        const double radius = fields.surfaceRadiusMeters[column];
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
        const double surfaceTemperature = states[surfaceCell].temperatureKelvin;
        solidAngleSum += solidAngle;
        weightedRadius += solidAngle * radius;
        weightedSurfaceTemperature += solidAngle * surfaceTemperature;
        minimumRadius = std::min(minimumRadius, radius);
        maximumRadius = std::max(maximumRadius, radius);
        peakSurfaceTemperature = std::max(peakSurfaceTemperature, surfaceTemperature);
        for (const auto& component : states[surfaceCell].components) {
            surfaceMassSum += component.solidMassKilograms + component.liquidMassKilograms;
            surfaceLiquidMassSum += component.liquidMassKilograms;
        }
    }

    double coreZoneIronMass = 0.0;
    double coreZoneTotalMass = 0.0;
    for (const auto& entry : world::componentsAt(fields, 0U)) {
        coreZoneTotalMass += entry.kilograms;
        if (entry.component == thermodynamics::ironComponent) {
            coreZoneIronMass += entry.kilograms;
        }
    }
    const std::uint32_t coreOuterLayers = std::min(layerCount, 2U);
    for (std::uint32_t layer = 0U; layer < coreOuterLayers; ++layer) {
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::uint32_t cell = world::columnCellIndex(column, layer, layerCount);
            for (const auto& entry : world::componentsAt(fields, cell)) {
                coreZoneTotalMass += entry.kilograms;
                if (entry.component == thermodynamics::ironComponent) {
                    coreZoneIronMass += entry.kilograms;
                }
            }
        }
    }

    double mantleVolumeSum = 0.0;
    double mantleWeightedTemperature = 0.0;
    const std::uint32_t firstMantleLayer = layerCount >= 4U ? 2U : 0U;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        for (std::uint32_t layer = firstMantleLayer; layer + 1U < layerCount; ++layer) {
            const std::uint32_t cell = world::columnCellIndex(column, layer, layerCount);
            mantleVolumeSum += fields.volumeCubicMeters[cell];
            mantleWeightedTemperature += fields.volumeCubicMeters[cell] * states[cell].temperatureKelvin;
        }
    }

    return TectonicHistoryCheckpoint{
        .meanSurfaceRadiusMeters = solidAngleSum > 0.0 ? (weightedRadius / solidAngleSum) : 0.0,
        .reliefMeters = maximumRadius - minimumRadius,
        .meanSurfaceTemperatureKelvin = solidAngleSum > 0.0 ? (weightedSurfaceTemperature / solidAngleSum) : 0.0,
        .peakSurfaceTemperatureKelvin = peakSurfaceTemperature,
        .surfaceMeltFraction = surfaceMassSum > 0.0 ? (surfaceLiquidMassSum / surfaceMassSum) : 0.0,
        .coreZoneIronFraction = coreZoneTotalMass > 0.0 ? (coreZoneIronMass / coreZoneTotalMass) : 0.0,
        .coreTemperatureKelvin = states[0].temperatureKelvin,
        .mantleMeanTemperatureKelvin = mantleVolumeSum > 0.0 ? (mantleWeightedTemperature / mantleVolumeSum) : 0.0,
        .thrustFaultCount = ledger.activeThrustFaultColumnCount,
        .normalFaultCount = ledger.activeNormalFaultColumnCount,
        .strikeSlipFaultCount = ledger.activeStrikeSlipFaultColumnCount,
        .activeVolcanicCount = ledger.activeVolcanicColumnCount,
        .cumulativeVolcanicMassKilograms = cumulativeVolcanicMassKilograms,
        .convectiveHeatTransportTerawatts = ledger.convectiveHeatTransportWatts * 1.0e-12,
    };
}

void printTectonicCheckpoint(const char* label, const TectonicHistoryCheckpoint& state, double stepMilliseconds) {
    std::printf("  %-10s | R=%6.4f Mm | relief=%5.2f km | T_s=%6.1f/%6.1f K | melt=%5.1f%% | coreFe=%5.1f%% | "
                "T_m=%6.1f K | T_c=%6.1f K | faults=%3u/%3u/%2u | volc=%3u | Q_c=%5.1f TW | %5.2f ms\n",
                label, state.meanSurfaceRadiusMeters * 1.0e-6, state.reliefMeters * 1.0e-3,
                state.meanSurfaceTemperatureKelvin, state.peakSurfaceTemperatureKelvin,
                state.surfaceMeltFraction * 100.0, state.coreZoneIronFraction * 100.0,
                state.mantleMeanTemperatureKelvin, state.coreTemperatureKelvin, state.thrustFaultCount,
                state.normalFaultCount, state.strikeSlipFaultCount, state.activeVolcanicCount,
                state.convectiveHeatTransportTerawatts, stepMilliseconds);
}

int runSeedHistoryForSubdivision(std::uint32_t subdivisionLevel, core::WorkQueue& workQueue, std::size_t threadCount) {
    int failures = 0;
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = subdivisionLevel;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &workQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 initializes for convection history");
    if (!initialized) {
        return failures;
    }

    constexpr std::uint64_t totalSteps = 4568U;
    auto currentTime = time::deepTimeBoundary(0U, totalSteps).value();
    world::MaterialFields currentFields = *initialized->matter->fields;
    std::vector<thermodynamics::ThermodynamicState> currentStates = initialized->material;

    std::printf(
        "Seed 42 | %u cols x 8 layers (%zu cells) | %zu threads | 4,568 x 1 Myr convection+tectonics history:\n",
        currentFields.grid->totalCellCount, world::cellCount(currentFields), threadCount);
    printTectonicCheckpoint("0 yr", summarizeTectonicHistoryState(currentFields, currentStates, {}, 0.0), 0.0);

    // Measure short-timescale magma-ocean checkpoints (100 yr and 10 kyr) from Year-0 state via Strang splitting.
    for (const auto& [shortLabel, years] :
         std::array<std::pair<const char*, double>, 2>{std::pair{"100 yr", 100.0}, std::pair{"10 kyr", 10000.0}}) {
        const time::ExactSeconds duration{
            static_cast<std::int64_t>(std::llround(years * chronology::secondsPerJulianYear))};
        const time::ExactSeconds firstHalfDuration = duration / 2U;
        const time::ExactSeconds secondHalfDuration = duration - firstHalfDuration;
        const time::PhysicalInterval fullInterval{time::ExactSeconds{0}, duration};
        const time::PhysicalInterval firstHalf{time::ExactSeconds{0}, firstHalfDuration};
        const time::PhysicalInterval secondHalf{firstHalfDuration, secondHalfDuration};
        const auto started = std::chrono::steady_clock::now();
        auto firstThermal =
            thermalEvolution::evolveThermalState(currentFields, currentStates, firstHalf, {}, &workQueue);
        auto shortRadial = firstThermal ? radialMechanics::evolveRadialMechanics(
                                              firstThermal->fields, firstThermal->states, fullInterval, {}, &workQueue)
                                        : std::unexpected(firstThermal.error());
        auto shortTectonics = shortRadial ? crustalTectonics::evolveConvectionAndTectonics(
                                                shortRadial->fields, shortRadial->states, fullInterval, {}, &workQueue)
                                          : std::unexpected(shortRadial.error());
        auto shortSurface = shortTectonics
                                ? surfaceFlow::evolvePlanetSurfaceFlow(shortTectonics->fields, shortTectonics->states,
                                                                       fullInterval, {}, &workQueue)
                                : std::unexpected(shortTectonics.error());
        auto secondThermal = shortSurface ? thermalEvolution::evolveThermalState(
                                                shortSurface->fields, shortSurface->states, secondHalf, {}, &workQueue)
                                          : std::unexpected(shortSurface.error());
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        requireSimulationCondition(failures, secondThermal.has_value(), "Short-timescale checkpoint succeeds");
        if (secondThermal) {
            printTectonicCheckpoint(shortLabel,
                                    summarizeTectonicHistoryState(secondThermal->fields, secondThermal->states,
                                                                  shortTectonics->ledger, 0.0),
                                    elapsedMilliseconds);
        }
    }

    double maximumSpeciesError = 0.0;
    double maximumEnergyRelativeError = 0.0;
    double cumulativeVolcanicMass = 0.0;
    double totalThermalMilliseconds = 0.0;
    double totalRadialMilliseconds = 0.0;
    double totalTectonicsMilliseconds = 0.0;
    double totalSurfaceFlowMilliseconds = 0.0;
    const auto startedAll = std::chrono::steady_clock::now();

    for (std::uint64_t step = 1U; step <= totalSteps; ++step) {
        const auto prepared = time::prepareDeepTimeSample(currentTime).value();
        const time::ExactSeconds firstHalfDuration = prepared.physical.durationSeconds / 2U;
        const time::ExactSeconds secondHalfDuration = prepared.physical.durationSeconds - firstHalfDuration;
        const time::PhysicalInterval firstHalfInterval{prepared.physical.beginSeconds, firstHalfDuration};
        const time::PhysicalInterval secondHalfInterval{prepared.physical.beginSeconds + firstHalfDuration,
                                                        secondHalfDuration};

        const auto stepStarted = std::chrono::steady_clock::now();
        auto thermalFirst =
            thermalEvolution::evolveThermalState(currentFields, currentStates, firstHalfInterval, {}, &workQueue);
        const auto afterThermalFirst = std::chrono::steady_clock::now();
        if (!thermalFirst) {
            std::fprintf(stderr, "  step %llu thermalFirst error: %s\n", static_cast<unsigned long long>(step),
                         thermalFirst.error().c_str());
            requireSimulationCondition(failures, false, "History thermal first half succeeds");
            return failures;
        }
        auto radial = radialMechanics::evolveRadialMechanics(thermalFirst->fields, thermalFirst->states,
                                                             prepared.physical, {}, &workQueue);
        const auto afterRadial = std::chrono::steady_clock::now();
        if (!radial) {
            std::fprintf(stderr, "  step %llu radial error: %s\n", static_cast<unsigned long long>(step),
                         radial.error().c_str());
            requireSimulationCondition(failures, false, "History radial step succeeds");
            return failures;
        }
        auto tectonics = crustalTectonics::evolveConvectionAndTectonics(radial->fields, radial->states,
                                                                        prepared.physical, {}, &workQueue);
        const auto afterTectonics = std::chrono::steady_clock::now();
        if (!tectonics) {
            std::fprintf(stderr, "  step %llu tectonics error: %s\n", static_cast<unsigned long long>(step),
                         tectonics.error().c_str());
            requireSimulationCondition(failures, false, "History convection/tectonics step succeeds");
            return failures;
        }
        auto surface = surfaceFlow::evolvePlanetSurfaceFlow(tectonics->fields, tectonics->states, prepared.physical, {},
                                                            &workQueue);
        const auto afterSurfaceFlow = std::chrono::steady_clock::now();
        if (!surface) {
            std::fprintf(stderr, "  step %llu surfaceFlow error: %s\n", static_cast<unsigned long long>(step),
                         surface.error().c_str());
            requireSimulationCondition(failures, false, "History surface-flow step succeeds");
            return failures;
        }
        auto thermalSecond =
            thermalEvolution::evolveThermalState(surface->fields, surface->states, secondHalfInterval, {}, &workQueue);
        const auto afterThermalSecond = std::chrono::steady_clock::now();
        if (!thermalSecond) {
            std::fprintf(stderr, "  step %llu thermalSecond error: %s\n", static_cast<unsigned long long>(step),
                         thermalSecond.error().c_str());
            requireSimulationCondition(failures, false, "History thermal second half succeeds");
            return failures;
        }

        const double thermalMilliseconds =
            std::chrono::duration<double, std::milli>(afterThermalFirst - stepStarted).count() +
            std::chrono::duration<double, std::milli>(afterThermalSecond - afterSurfaceFlow).count();
        const double radialMilliseconds =
            std::chrono::duration<double, std::milli>(afterRadial - afterThermalFirst).count();
        const double tectonicsMilliseconds =
            std::chrono::duration<double, std::milli>(afterTectonics - afterRadial).count();
        const double surfaceMilliseconds =
            std::chrono::duration<double, std::milli>(afterSurfaceFlow - afterTectonics).count();
        totalThermalMilliseconds += thermalMilliseconds;
        totalRadialMilliseconds += radialMilliseconds;
        totalTectonicsMilliseconds += tectonicsMilliseconds;
        totalSurfaceFlowMilliseconds += surfaceMilliseconds;
        const double stepMilliseconds =
            thermalMilliseconds + radialMilliseconds + tectonicsMilliseconds + surfaceMilliseconds;

        maximumSpeciesError = std::max({maximumSpeciesError, radial->ledger.maximumSpeciesMassRelativeError,
                                        tectonics->ledger.totalSpeciesMassRelativeError});
        const double thermalEnergyScale = std::max({std::abs(thermalFirst->ledger.radiatedEnergyOutputJoules) +
                                                        std::abs(thermalSecond->ledger.radiatedEnergyOutputJoules),
                                                    std::abs(thermalFirst->ledger.solarEnergyInputJoules) +
                                                        std::abs(thermalSecond->ledger.solarEnergyInputJoules),
                                                    1.0});
        const double stepThermalRelativeError = (std::abs(thermalFirst->ledger.balanceResidualJoules) +
                                                 std::abs(thermalSecond->ledger.balanceResidualJoules)) /
                                                thermalEnergyScale;
        maximumEnergyRelativeError = std::max(maximumEnergyRelativeError, stepThermalRelativeError);
        cumulativeVolcanicMass += tectonics->ledger.eruptedVolcanicMassKilograms;
        currentFields = std::move(thermalSecond->fields);
        currentStates = std::move(thermalSecond->states);
        currentTime = prepared.after;

        if (step == 1U || step == 2U || step == 5U || step == 10U || step == 100U || step == 1000U ||
            step == totalSteps) {
            const char* label = step == 1U      ? "1 Myr"
                                : step == 2U    ? "2 Myr"
                                : step == 5U    ? "5 Myr"
                                : step == 10U   ? "10 Myr"
                                : step == 100U  ? "100 Myr"
                                : step == 1000U ? "1 Gyr"
                                                : "4.568 Gyr";
            printTectonicCheckpoint(
                label,
                summarizeTectonicHistoryState(currentFields, currentStates, tectonics->ledger, cumulativeVolcanicMass),
                stepMilliseconds);
        }
    }

    double equatorialTemperatureSum = 0.0;
    double equatorialSolidAngleSum = 0.0;
    double polarTemperatureSum = 0.0;
    double polarSolidAngleSum = 0.0;
    const auto& finalGrid = *currentFields.grid;
    for (std::uint32_t column = 0U; column < finalGrid.totalCellCount; ++column) {
        const double absoluteLatitudeSine = std::abs(finalGrid.cellDirections[column].coordinateY);
        const double solidAngle = finalGrid.cellSolidAnglesSteradians[column];
        const double temperature =
            currentStates[world::surfaceCellIndex(column, currentFields.radialLayerCount)].temperatureKelvin;
        if (absoluteLatitudeSine < 0.25) {
            equatorialTemperatureSum += solidAngle * temperature;
            equatorialSolidAngleSum += solidAngle;
        } else if (absoluteLatitudeSine > 0.85) {
            polarTemperatureSum += solidAngle * temperature;
            polarSolidAngleSum += solidAngle;
        }
    }
    const double equatorialMeanTemperature =
        equatorialSolidAngleSum > 0.0 ? (equatorialTemperatureSum / equatorialSolidAngleSum) : 0.0;
    const double polarMeanTemperature = polarSolidAngleSum > 0.0 ? (polarTemperatureSum / polarSolidAngleSum) : 0.0;
    requireSimulationCondition(failures, equatorialMeanTemperature > polarMeanTemperature + 20.0,
                               "4.568 Gyr solid rocky planet maintains warmer equator than poles");

    requireSimulationCondition(failures, maximumSpeciesError < 1.0e-13,
                               "Full 4.568 Gyr history conserves all species masses to < 1e-13");
    requireSimulationCondition(failures, maximumEnergyRelativeError < 1.0e-12,
                               "Full 4.568 Gyr history conserves thermal energy to < 1e-12");

    const double totalSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - startedAll).count();
    const double stepsDouble = static_cast<double>(totalSteps);
    std::printf("  4.568 Gyr climate: equator=%.2f K | poles=%.2f K | cumVolc=%.3e kg\n", equatorialMeanTemperature,
                polarMeanTemperature, cumulativeVolcanicMass);
    std::printf("  Timing (mean ms/step): total=%.2f | thermal=%.2f | radial=%.2f | convection+tectonics=%.2f | "
                "surfaceFlow=%.2f | wall=%.2f s | maxMassErr=%.3e | maxEnergyErr=%.3e\n",
                (totalSeconds * 1000.0) / stepsDouble, totalThermalMilliseconds / stepsDouble,
                totalRadialMilliseconds / stepsDouble, totalTectonicsMilliseconds / stepsDouble,
                totalSurfaceFlowMilliseconds / stepsDouble, totalSeconds, maximumSpeciesError,
                maximumEnergyRelativeError);
    return failures;
}

} // namespace

// Explicit-only whole-planet Seed 42 (642 cols & 2,562 cols x 8 layers) coupled 0 -> 4.568 Gyr measurement.
int runConvectionTectonicsHistoryBenchmark() {
    const std::size_t threadCount = std::max<std::size_t>(4U, std::thread::hardware_concurrency());
    core::WorkQueue workQueue{threadCount};
    int failures = 0;
    failures += runSeedHistoryForSubdivision(3U, workQueue, threadCount); // 642 cols
    failures += runSeedHistoryForSubdivision(4U, workQueue, threadCount); // 2,562 cols
    return failures;
}

} // namespace derivean::simulation::test
