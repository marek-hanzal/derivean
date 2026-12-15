#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

struct StepSizeConvergenceOutcome {
    double meanSurfaceTemperatureKelvin = 0.0;
    double maximumSurfaceTemperatureKelvin = 0.0;
    double cumulativeVolcanicMassKilograms = 0.0;
    std::uint32_t finalFaultCount = 0U;
    std::uint32_t finalVolcanicCount = 0U;
    double peakReliefMeters = 0.0;
};

[[nodiscard]] StepSizeConvergenceOutcome runStrangToTwoMegayears(
    const planetInitialization::InitializedPlanet& initialPlanet, std::uint32_t stepCountForTwoMegayears,
    core::WorkQueue& workQueue, int& failures) {
    world::MaterialFields fields = *initialPlanet.matter->fields;
    std::vector<thermodynamics::ThermodynamicState> states = initialPlanet.material;
    const double stepYears = 2'000'000.0 / static_cast<double>(stepCountForTwoMegayears);
    const time::ExactSeconds stepDuration{
        static_cast<std::int64_t>(std::llround(stepYears * chronology::secondsPerJulianYear))};
    const time::ExactSeconds firstHalfDuration = stepDuration / 2U;
    const time::ExactSeconds secondHalfDuration = stepDuration - firstHalfDuration;

    double cumulativeVolcanicMass = 0.0;
    std::uint32_t finalFaults = 0U;
    std::uint32_t finalVolcanoes = 0U;
    time::ExactSeconds elapsed{0};
    crustalTectonics::PlanetaryMorphologyMemory morphologyMemory{};
    bool hasMorphologyMemory = false;

    for (std::uint32_t step = 0U; step < stepCountForTwoMegayears; ++step) {
        const time::PhysicalInterval firstHalf{elapsed, firstHalfDuration};
        const time::PhysicalInterval fullStep{elapsed, stepDuration};
        const time::PhysicalInterval secondHalf{elapsed + firstHalfDuration, secondHalfDuration};

        auto thermalFirst = thermalEvolution::evolveThermalState(fields, states, firstHalf, {}, &workQueue);
        requireSimulationCondition(failures, thermalFirst.has_value(), "Strang dt-convergence thermal first half");
        if (!thermalFirst) {
            return {};
        }
        auto radial = radialMechanics::evolveRadialMechanics(thermalFirst->fields, thermalFirst->states, fullStep, {},
                                                             &workQueue);
        requireSimulationCondition(failures, radial.has_value(), "Strang dt-convergence radial step");
        if (!radial) {
            return {};
        }
        auto tectonics =
            crustalTectonics::evolveConvectionAndTectonics(radial->fields, radial->states, fullStep, {}, &workQueue,
                                                           hasMorphologyMemory ? &morphologyMemory : nullptr);
        requireSimulationCondition(failures, tectonics.has_value(), "Strang dt-convergence tectonics step");
        if (!tectonics) {
            return {};
        }
        morphologyMemory = std::move(tectonics->morphologyMemory);
        hasMorphologyMemory = true;
        auto surface =
            surfaceFlow::evolvePlanetSurfaceFlow(tectonics->fields, tectonics->states, fullStep, {}, &workQueue);
        requireSimulationCondition(failures, surface.has_value(), "Strang dt-convergence surface flow step");
        if (!surface) {
            return {};
        }
        auto thermalSecond =
            thermalEvolution::evolveThermalState(surface->fields, surface->states, secondHalf, {}, &workQueue);
        requireSimulationCondition(failures, thermalSecond.has_value(), "Strang dt-convergence thermal second half");
        if (!thermalSecond) {
            return {};
        }

        cumulativeVolcanicMass += tectonics->ledger.eruptedVolcanicMassKilograms;
        finalFaults = tectonics->ledger.activeFaultColumnCount;
        finalVolcanoes = tectonics->ledger.activeVolcanicColumnCount;
        fields = std::move(thermalSecond->fields);
        states = std::move(thermalSecond->states);
        elapsed = elapsed + stepDuration;
    }

    const auto& grid = *fields.grid;
    double weightedTemperature = 0.0;
    double totalSolidAngle = 0.0;
    double maximumTemperature = 0.0;
    const auto [minimumRadiusIterator, maximumRadiusIterator] = std::ranges::minmax_element(fields.surfaceRadiusMeters);
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        const double temperature = states[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
        weightedTemperature += solidAngle * temperature;
        totalSolidAngle += solidAngle;
        maximumTemperature = std::max(maximumTemperature, temperature);
    }
    return StepSizeConvergenceOutcome{
        .meanSurfaceTemperatureKelvin = totalSolidAngle > 0.0 ? (weightedTemperature / totalSolidAngle) : 0.0,
        .maximumSurfaceTemperatureKelvin = maximumTemperature,
        .cumulativeVolcanicMassKilograms = cumulativeVolcanicMass,
        .finalFaultCount = finalFaults,
        .finalVolcanicCount = finalVolcanoes,
        .peakReliefMeters = *maximumRadiusIterator - *minimumRadiusIterator,
    };
}

} // namespace

int runCrustalTectonicsIntegrationTests() {
    int failures = 0;
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 3U; // 642 columns x 8 layers
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.05;

    core::WorkQueue singleQueue{1U};
    core::WorkQueue fourQueue{4U};
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &fourQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 (642 cols) initializes for tectonics");
    if (!initialized) {
        return failures;
    }

    auto currentTime = time::deepTimeBoundary(0U, 4568U).value();
    auto stepOneTime = time::prepareDeepTimeSample(currentTime).value();

    auto thermal = thermalEvolution::evolveThermalState(*initialized->matter->fields, initialized->material,
                                                        stepOneTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, thermal.has_value(), "Step 1 thermal evolution succeeds");
    if (!thermal) {
        return failures;
    }
    auto radial =
        radialMechanics::evolveRadialMechanics(thermal->fields, thermal->states, stepOneTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, radial.has_value(), "Step 1 radial mechanics succeeds");
    if (!radial) {
        return failures;
    }

    auto singleTectonics = crustalTectonics::evolveConvectionAndTectonics(radial->fields, radial->states,
                                                                          stepOneTime.physical, {}, &singleQueue);
    auto fourTectonics = crustalTectonics::evolveConvectionAndTectonics(radial->fields, radial->states,
                                                                        stepOneTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, singleTectonics.has_value(), "1T convection and tectonics step 1 succeeds");
    if (!singleTectonics) {
        std::fprintf(stderr, "  1T step 1 error: %s\n", singleTectonics.error().c_str());
    }
    requireSimulationCondition(failures, fourTectonics.has_value(), "4T convection and tectonics step 1 succeeds");
    if (!fourTectonics) {
        std::fprintf(stderr, "  4T step 1 error: %s\n", fourTectonics.error().c_str());
    }
    if (!singleTectonics || !fourTectonics) {
        return failures;
    }

    requireSimulationCondition(
        failures,
        singleTectonics->fields.components == fourTectonics->fields.components &&
            singleTectonics->fields.internalEnergyJoules == fourTectonics->fields.internalEnergyJoules &&
            singleTectonics->fields.surfaceRadiusMeters == fourTectonics->fields.surfaceRadiusMeters &&
            singleTectonics->morphologyMemory == fourTectonics->morphologyMemory,
        "Convection, tectonics, and morphology memory are 100% bitwise identical across 1T and 4T");
    requireSimulationCondition(failures, fourTectonics->ledger.totalSpeciesMassRelativeError < 1.0e-13,
                               "Convection and tectonics conserves all species masses to < 1e-13");
    requireSimulationCondition(failures, fourTectonics->ledger.maximumDivergenceRelativeResidual < 1.0e-8,
                               "Convection and tectonics achieves divergence-free flow");

    auto surfaceOne = surfaceFlow::evolvePlanetSurfaceFlow(fourTectonics->fields, fourTectonics->states,
                                                           stepOneTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, surfaceOne.has_value(), "Step 1 surface flow succeeds after volcanism");
    if (!surfaceOne) {
        std::fprintf(stderr, "  step 1 surfaceFlow error: %s\n", surfaceOne.error().c_str());
        return failures;
    }

    // Advance a second 1 Myr step to verify steady multi-step coupling after core differentiation & lid formation.
    auto stepTwoTime = time::prepareDeepTimeSample(stepOneTime.after).value();
    auto thermalTwo = thermalEvolution::evolveThermalState(surfaceOne->fields, surfaceOne->states, stepTwoTime.physical,
                                                           {}, &fourQueue);
    requireSimulationCondition(failures, thermalTwo.has_value(), "Step 2 thermal evolution succeeds");
    if (!thermalTwo) {
        std::fprintf(stderr, "  step 2 thermal error: %s\n", thermalTwo.error().c_str());
        return failures;
    }
    auto radialTwo = radialMechanics::evolveRadialMechanics(thermalTwo->fields, thermalTwo->states,
                                                            stepTwoTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, radialTwo.has_value(), "Step 2 radial mechanics succeeds");
    if (!radialTwo) {
        std::fprintf(stderr, "  step 2 radial error: %s\n", radialTwo.error().c_str());
        return failures;
    }
    auto tectonicsTwo = crustalTectonics::evolveConvectionAndTectonics(
        radialTwo->fields, radialTwo->states, stepTwoTime.physical, {}, &fourQueue, &fourTectonics->morphologyMemory);
    requireSimulationCondition(failures, tectonicsTwo.has_value(), "Step 2 convection and tectonics succeeds");
    if (!tectonicsTwo) {
        std::fprintf(stderr, "  step 2 tectonics error: %s\n", tectonicsTwo.error().c_str());
        return failures;
    }
    auto surfaceTwo = surfaceFlow::evolvePlanetSurfaceFlow(tectonicsTwo->fields, tectonicsTwo->states,
                                                           stepTwoTime.physical, {}, &fourQueue);
    requireSimulationCondition(failures, surfaceTwo.has_value(), "Step 2 surface flow succeeds");
    if (!surfaceTwo) {
        std::fprintf(stderr, "  step 2 surfaceFlow error: %s\n", surfaceTwo.error().c_str());
        return failures;
    }

    if (currentTest.verbose) {
        std::printf(
            "[crustalTectonics] step1: iters=%u divRes=%.3e faults=%u (T=%u N=%u S=%u) volc=%u relief=%.2f km\n",
            fourTectonics->ledger.pressureSolverIterations, fourTectonics->ledger.maximumDivergenceRelativeResidual,
            fourTectonics->ledger.activeFaultColumnCount, fourTectonics->ledger.activeThrustFaultColumnCount,
            fourTectonics->ledger.activeNormalFaultColumnCount, fourTectonics->ledger.activeStrikeSlipFaultColumnCount,
            fourTectonics->ledger.activeVolcanicColumnCount,
            fourTectonics->ledger.peakMountainToRiftReliefMeters * 1.0e-3);
        std::printf(
            "[crustalTectonics] step2: iters=%u divRes=%.3e faults=%u (T=%u N=%u S=%u) volc=%u relief=%.2f km\n",
            tectonicsTwo->ledger.pressureSolverIterations, tectonicsTwo->ledger.maximumDivergenceRelativeResidual,
            tectonicsTwo->ledger.activeFaultColumnCount, tectonicsTwo->ledger.activeThrustFaultColumnCount,
            tectonicsTwo->ledger.activeNormalFaultColumnCount, tectonicsTwo->ledger.activeStrikeSlipFaultColumnCount,
            tectonicsTwo->ledger.activeVolcanicColumnCount,
            tectonicsTwo->ledger.peakMountainToRiftReliefMeters * 1.0e-3);
    }

    // Verify coarse-step 1.142 Gyr (stepCount = 4) and Day Time 3600 s stability across all 4 planetary stages.
    auto coarseTime = time::deepTimeBoundary(0U, 4U).value();
    auto coarseStep = time::prepareDeepTimeSample(coarseTime).value();
    auto coarseThermal = thermalEvolution::evolveThermalState(*initialized->matter->fields, initialized->material,
                                                              coarseStep.physical, {}, &fourQueue);
    auto coarseRadial = radialMechanics::evolveRadialMechanics(coarseThermal->fields, coarseThermal->states,
                                                               coarseStep.physical, {}, &fourQueue);
    auto coarseTectonics = crustalTectonics::evolveConvectionAndTectonics(coarseRadial->fields, coarseRadial->states,
                                                                          coarseStep.physical, {}, &fourQueue);
    requireSimulationCondition(failures, coarseTectonics.has_value(), "Coarse 1.142 Gyr tectonics step succeeds");
    if (!coarseTectonics) {
        std::fprintf(stderr, "  coarse tectonics error: %s\n", coarseTectonics.error().c_str());
        return failures;
    }
    auto coarseSurface = surfaceFlow::evolvePlanetSurfaceFlow(coarseTectonics->fields, coarseTectonics->states,
                                                              coarseStep.physical, {}, &fourQueue);
    requireSimulationCondition(failures, coarseSurface.has_value(), "Coarse 1.142 Gyr surface flow succeeds");
    if (!coarseSurface) {
        std::fprintf(stderr, "  coarse surfaceFlow error: %s\n", coarseSurface.error().c_str());
        return failures;
    }

    const time::PhysicalInterval dayInterval{
        .beginSeconds = coarseStep.after.elapsedSeconds,
        .durationSeconds = time::ExactSeconds{3600},
    };
    auto dayThermal =
        thermalEvolution::evolveThermalState(coarseSurface->fields, coarseSurface->states, dayInterval, {}, &fourQueue);
    requireSimulationCondition(failures, dayThermal.has_value(), "Day Time 3600 s thermal succeeds");
    if (!dayThermal) {
        std::fprintf(stderr, "  day thermal error: %s\n", dayThermal.error().c_str());
        return failures;
    }
    auto dayRadial =
        radialMechanics::evolveRadialMechanics(dayThermal->fields, dayThermal->states, dayInterval, {}, &fourQueue);
    requireSimulationCondition(failures, dayRadial.has_value(), "Day Time 3600 s radial succeeds");
    if (!dayRadial) {
        std::fprintf(stderr, "  day radial error: %s\n", dayRadial.error().c_str());
        return failures;
    }
    auto dayTectonics = crustalTectonics::evolveConvectionAndTectonics(dayRadial->fields, dayRadial->states,
                                                                       dayInterval, {}, &fourQueue);
    requireSimulationCondition(failures, dayTectonics.has_value(), "Day Time 3600 s tectonics step succeeds");
    if (!dayTectonics) {
        std::fprintf(stderr, "  day tectonics error: %s\n", dayTectonics.error().c_str());
        return failures;
    }
    auto daySurface =
        surfaceFlow::evolvePlanetSurfaceFlow(dayTectonics->fields, dayTectonics->states, dayInterval, {}, &fourQueue);
    requireSimulationCondition(failures, daySurface.has_value(), "Day Time 3600 s surface flow succeeds");
    if (!daySurface) {
        std::fprintf(stderr, "  day surfaceFlow error: %s\n", daySurface.error().c_str());
        return failures;
    }

    // Complete all 4 coarse Deep Time steps (0 -> 4.568 Gyr in 4 x 1.142 Gyr steps).
    world::MaterialFields coarseFields = daySurface->fields;
    std::vector<thermodynamics::ThermodynamicState> coarseStates = daySurface->states;
    auto deepClock = coarseStep.after;
    for (int stepIndex = 2; stepIndex <= 4; ++stepIndex) {
        auto nextPrepared = time::prepareDeepTimeSample(deepClock).value();
        auto thermalStep =
            thermalEvolution::evolveThermalState(coarseFields, coarseStates, nextPrepared.physical, {}, &fourQueue);
        requireSimulationCondition(failures, thermalStep.has_value(), "Coarse thermal step succeeds");
        if (!thermalStep) {
            std::fprintf(stderr, "  coarse step %d thermal error: %s\n", stepIndex, thermalStep.error().c_str());
            break;
        }
        auto radialStep = radialMechanics::evolveRadialMechanics(thermalStep->fields, thermalStep->states,
                                                                 nextPrepared.physical, {}, &fourQueue);
        requireSimulationCondition(failures, radialStep.has_value(), "Coarse radial step succeeds");
        if (!radialStep) {
            std::fprintf(stderr, "  coarse step %d radial error: %s\n", stepIndex, radialStep.error().c_str());
            break;
        }
        auto tectonicsStep = crustalTectonics::evolveConvectionAndTectonics(radialStep->fields, radialStep->states,
                                                                            nextPrepared.physical, {}, &fourQueue);
        requireSimulationCondition(failures, tectonicsStep.has_value(), "Coarse tectonics step succeeds");
        if (!tectonicsStep) {
            std::fprintf(stderr, "  coarse step %d tectonics error: %s\n", stepIndex, tectonicsStep.error().c_str());
            break;
        }
        auto surfaceStep = surfaceFlow::evolvePlanetSurfaceFlow(tectonicsStep->fields, tectonicsStep->states,
                                                                nextPrepared.physical, {}, &fourQueue);
        requireSimulationCondition(failures, surfaceStep.has_value(), "Coarse surfaceFlow step succeeds");
        if (!surfaceStep) {
            std::fprintf(stderr, "  coarse step %d surfaceFlow error: %s\n", stepIndex, surfaceStep.error().c_str());
            break;
        }
        coarseFields = std::move(surfaceStep->fields);
        coarseStates = std::move(surfaceStep->states);
        deepClock = nextPrepared.after;
    }

    // Verify 2 Myr Strang-split dt-convergence across dt = 1 Myr (2 steps), 500 kyr (4 steps), and 100 kyr (20 steps)
    // on both 642-col and 2,562-col Seed 42 meshes.
    const auto verifyTwoMegayearConvergence = [&](const planetInitialization::InitializedPlanet& planet,
                                                  const char* label) {
        const auto coarse = runStrangToTwoMegayears(planet, 2U, fourQueue, failures);
        const auto medium = runStrangToTwoMegayears(planet, 4U, fourQueue, failures);
        const auto fine = runStrangToTwoMegayears(planet, 20U, fourQueue, failures);
        if (currentTest.verbose) {
            std::printf("[dt-convergence 2 Myr %s]\n"
                        "  dt=1 Myr   (2 steps):  T_mean=%6.2f K  T_max=%6.2f K  faults=%3u  volc=%2u  "
                        "cumVolc=%.3e kg  relief=%.2f km\n"
                        "  dt=500 kyr (4 steps):  T_mean=%6.2f K  T_max=%6.2f K  faults=%3u  volc=%2u  "
                        "cumVolc=%.3e kg  relief=%.2f km\n"
                        "  dt=100 kyr (20 steps): T_mean=%6.2f K  T_max=%6.2f K  faults=%3u  volc=%2u  "
                        "cumVolc=%.3e kg  relief=%.2f km\n",
                        label, coarse.meanSurfaceTemperatureKelvin, coarse.maximumSurfaceTemperatureKelvin,
                        coarse.finalFaultCount, coarse.finalVolcanicCount, coarse.cumulativeVolcanicMassKilograms,
                        coarse.peakReliefMeters * 1.0e-3, medium.meanSurfaceTemperatureKelvin,
                        medium.maximumSurfaceTemperatureKelvin, medium.finalFaultCount, medium.finalVolcanicCount,
                        medium.cumulativeVolcanicMassKilograms, medium.peakReliefMeters * 1.0e-3,
                        fine.meanSurfaceTemperatureKelvin, fine.maximumSurfaceTemperatureKelvin, fine.finalFaultCount,
                        fine.finalVolcanicCount, fine.cumulativeVolcanicMassKilograms, fine.peakReliefMeters * 1.0e-3);
        }
        requireSimulationCondition(
            failures,
            std::abs(coarse.meanSurfaceTemperatureKelvin - fine.meanSurfaceTemperatureKelvin) < 2.0 &&
                std::abs(medium.meanSurfaceTemperatureKelvin - fine.meanSurfaceTemperatureKelvin) < 1.0,
            "2 Myr mean surface temperature converges smoothly across dt = 1 Myr, 500 kyr, and 100 kyr");
        requireSimulationCondition(
            failures, std::abs(coarse.maximumSurfaceTemperatureKelvin - fine.maximumSurfaceTemperatureKelvin) < 30.0,
            "2 Myr peak volcanic surface temperature converges without un-radiated impulse cliff");
        requireSimulationCondition(
            failures,
            coarse.cumulativeVolcanicMassKilograms > 0.0 && fine.cumulativeVolcanicMassKilograms > 0.0 &&
                coarse.cumulativeVolcanicMassKilograms < 1.8 * fine.cumulativeVolcanicMassKilograms &&
                medium.cumulativeVolcanicMassKilograms < 1.4 * fine.cumulativeVolcanicMassKilograms,
            "2 Myr cumulative erupted volcanic mass converges consistently across dt = 1 Myr, 500 kyr, and 100 kyr");
        requireSimulationCondition(
            failures, coarse.finalFaultCount > 0U && medium.finalFaultCount > 0U && fine.finalFaultCount > 0U,
            "2 Myr active tectonic faulting persists across dt = 1 Myr, 500 kyr, and 100 kyr without collapsing");
    };

    verifyTwoMegayearConvergence(*initialized, "642-col");
    planetInitialization::PlanetInitializationConfiguration highResolutionConfiguration = initializationConfiguration;
    highResolutionConfiguration.subdivisionLevel = 4U; // 2,562 columns x 8 layers
    auto initializedHighResolution =
        planetInitialization::initializePlanet(highResolutionConfiguration, {}, &fourQueue);
    requireSimulationCondition(failures, initializedHighResolution.has_value(),
                               "Seed 42 (2,562 cols) initializes for dt-convergence");
    if (initializedHighResolution) {
        verifyTwoMegayearConvergence(*initializedHighResolution, "2562-col");
    }
    return failures;
}

} // namespace derivean::simulation::test
