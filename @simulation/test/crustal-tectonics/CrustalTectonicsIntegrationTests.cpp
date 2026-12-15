#include "SimulationTestSupport.hpp"

#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdio>
#include <vector>

namespace derivean::simulation::test {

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
            singleTectonics->fields.surfaceRadiusMeters == fourTectonics->fields.surfaceRadiusMeters,
        "Convection and tectonics step is 100% bitwise identical across 1T and 4T");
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
    auto tectonicsTwo = crustalTectonics::evolveConvectionAndTectonics(radialTwo->fields, radialTwo->states,
                                                                       stepTwoTime.physical, {}, &fourQueue);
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
    return failures;
}

} // namespace derivean::simulation::test
