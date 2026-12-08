#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "runner/fn/SubmitSimulationFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

engine::world::SimulationWorldState buildWindyTelemetryWorld(
    double initialZonalWindMetersPerSecond, double surfaceDragCoefficient, double upperRayleighTimescaleSeconds
) {
    constexpr double uniformTemperatureKelvin = 300.0;
    AtmosphereWorldOptions options{};
    options.randomSeed = 38492ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.enableInteriorGeothermalHeat = false;
    options.enableRadiogenicDecay = false;
    options.initialMeanTemperatureKelvin = uniformTemperatureKelvin;
    options.referenceFluidDepthMeters = 10.0;
    auto& atmosphere = options.atmosphereConfiguration;
    atmosphere.enableAtmosphericDynamics = true;
    atmosphere.enableDryConvectiveAdjustment = false;
    atmosphere.sensibleHeatTransferCoefficient = 0.0;
    atmosphere.surfaceMomentumDragCoefficient = surfaceDragCoefficient;
    atmosphere.orographicDragCoefficient = 0.0;
    atmosphere.upperLayerRayleighDampingTimescaleSeconds = upperRayleighTimescaleSeconds;
    atmosphere.verticalMassExchangeTimescaleSeconds = 0.0;
    atmosphere.verticalMomentumMixingTimescaleSeconds = 0.0;
    atmosphere.initialLowerLayerTemperatureKelvin = uniformTemperatureKelvin;
    atmosphere.initialUpperLayerTemperatureKelvin = uniformTemperatureKelvin;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    worldState.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    worldState.planetConfiguration.astronomyConfiguration.presentSiderealAngularVelocityRadiansPerSecond = 0.0;

    const auto& grid = worldState.planetGrid;
    auto& initial = worldState.initialPlanetState;
    double initialKineticEnergyJoules = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        initial.bedrockElevationMeters[cellIndex] = 0.0;
        initial.fluidDepthMeters[cellIndex] = 10.0;
        const double lowerMass = initial.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = initial.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const auto& east = grid.cellEastTangents[cellIndex];
        const double velocityX = initialZonalWindMetersPerSecond * east.coordinateX;
        const double velocityY = initialZonalWindMetersPerSecond * east.coordinateY;
        const double velocityZ = initialZonalWindMetersPerSecond * east.coordinateZ;
        initial.atmosphereLowerLayerMomentumComponentX[cellIndex] = lowerMass * velocityX;
        initial.atmosphereLowerLayerMomentumComponentY[cellIndex] = lowerMass * velocityY;
        initial.atmosphereLowerLayerMomentumComponentZ[cellIndex] = lowerMass * velocityZ;
        initial.atmosphereUpperLayerMomentumComponentX[cellIndex] = upperMass * velocityX;
        initial.atmosphereUpperLayerMomentumComponentY[cellIndex] = upperMass * velocityY;
        initial.atmosphereUpperLayerMomentumComponentZ[cellIndex] = upperMass * velocityZ;
        initialKineticEnergyJoules +=
            0.5 * grid.cellAreasSquareMeters[cellIndex] * (lowerMass + upperMass) *
            (velocityX * velocityX + velocityY * velocityY + velocityZ * velocityZ);
    }
    initial.initialTotalAtmosphereKineticEnergyJoules = initialKineticEnergyJoules;
    worldState.currentPlanetState = initial;
    worldState.latestPlanetDiagnostics =
        simulation::planet::computePlanetDiagnostics(grid, worldState.planetConfiguration, initial);
    return worldState;
}

bool advanceSingleStepWithAsynchronousReadback(
    const render::device::GraphicsDevice& graphicsDevice, render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState, double stepDeltaSeconds
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr || !simulationEngine.beginFrameSubmission(commandBuffer, worldState)) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        return false;
    }
    engine::world::advanceWorldSimulationClock(worldState, stepDeltaSeconds);
    ++worldState.completedSimulationSteps;
    if (!simulationEngine.dispatchFrameSimulation(commandBuffer, worldState, stepDeltaSeconds, true)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr);
        return false;
    }
    submitSimulationFrame(commandBuffer, simulationEngine);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return true;
}

bool verifyWindDecayTelemetryReplacement(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState worldState = buildWindyTelemetryWorld(1000.0, 0.0, 0.0);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, simulationEngine, worldState, 1, 1.0)) {
        simulationEngine.shutdown();
        return false;
    }
    const double stepOnePeakWaveSpeed = simulationEngine.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond();
    const double stepOneCourantNumber = worldState.latestPlanetDiagnostics.atmosphereCourantFriedrichsLewyNumber;
    const std::uint32_t windySubstepCount =
        simulationEngine.planAtmosphereDynamicsChunkSchedule(worldState, 7200.0).totalRequiredSubstepCount;

    worldState.planetConfiguration.atmosphereConfiguration.surfaceMomentumDragCoefficient = 1.0e6;
    worldState.planetConfiguration.atmosphereConfiguration.upperLayerRayleighDampingTimescaleSeconds = 1.0e-6;
    const bool asynchronousCompleted =
        advanceSingleStepWithAsynchronousReadback(graphicsDevice, simulationEngine, worldState, 1.0);
    const auto& stepTwoDiagnostics = worldState.latestPlanetDiagnostics;
    const double stepTwoAsynchronousPeakWaveSpeed = simulationEngine.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond();
    const double stepTwoAsynchronousCourantNumber = stepTwoDiagnostics.atmosphereCourantFriedrichsLewyNumber;
    const double stepTwoMaximumWind = std::max(
        stepTwoDiagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
        stepTwoDiagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond
    );
    const std::uint32_t calmedAsynchronousSubstepCount =
        simulationEngine.planAtmosphereDynamicsChunkSchedule(worldState, 7200.0).totalRequiredSubstepCount;
    const bool blockingCompleted =
        asynchronousCompleted && advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, simulationEngine, worldState, 1, 1.0);
    const double stepThreeBlockingPeakWaveSpeed = simulationEngine.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond();
    const std::uint32_t calmedBlockingSubstepCount =
        simulationEngine.planAtmosphereDynamicsChunkSchedule(worldState, 7200.0).totalRequiredSubstepCount;
    simulationEngine.shutdown();

    const bool passed =
        asynchronousCompleted && blockingCompleted && stepOnePeakWaveSpeed > 1300.0 && windySubstepCount > 220U &&
        stepTwoMaximumWind < 1.0 && stepTwoAsynchronousPeakWaveSpeed > 400.0 && stepTwoAsynchronousPeakWaveSpeed < 700.0 &&
        stepTwoAsynchronousCourantNumber > 0.0 && stepTwoAsynchronousCourantNumber < stepOneCourantNumber * 0.60 &&
        calmedAsynchronousSubstepCount < 130U && stepThreeBlockingPeakWaveSpeed > 400.0 &&
        stepThreeBlockingPeakWaveSpeed < 700.0 && calmedBlockingSubstepCount < 130U;

    std::printf(
        "[test-atmosphere-dynamics] telemetry decay (seed 38492): "
        "windyPeak=%.1f m/s (7200s=%u) -> calmedAsync=%.1f m/s (wind=%.2e, 7200s=%u) -> calmedSync=%.1f m/s (7200s=%u)\n",
        stepOnePeakWaveSpeed, windySubstepCount, stepTwoAsynchronousPeakWaveSpeed, stepTwoMaximumWind,
        calmedAsynchronousSubstepCount, stepThreeBlockingPeakWaveSpeed, calmedBlockingSubstepCount
    );
    if (!passed) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (telemetry wind-decay replacement)\n");
    }
    return passed;
}

bool verifyResetEquivalenceWithFreshInitialization(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState resetWorld = buildWindyTelemetryWorld(1000.0, 0.0, 0.0);
    render::simulation::GpuSimulationEngine resetEngine;
    if (!resetEngine.initialize(graphicsDevice, resetWorld) ||
        !advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, resetEngine, resetWorld, 1, 1.0)) {
        resetEngine.shutdown();
        return false;
    }

    // Reset back to calm default world while resetWorld.latestPlanetDiagnostics still holds stale 1000 m/s winds.
    resetWorld.planetConfiguration.atmosphereConfiguration.surfaceMomentumDragCoefficient = 0.0020;
    resetWorld.planetConfiguration.atmosphereConfiguration.upperLayerRayleighDampingTimescaleSeconds = 0.0;
    engine::world::resetSimulationWorld(resetWorld);

    engine::world::SimulationWorldState freshWorld = buildWindyTelemetryWorld(0.0, 0.0020, 0.0);
    engine::world::resetSimulationWorld(freshWorld);
    freshWorld.currentPlanetState = freshWorld.initialPlanetState;
    freshWorld.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        freshWorld.planetGrid, freshWorld.planetConfiguration, freshWorld.initialPlanetState
    );
    freshWorld.requiresGpuPlanetReset = false;

    render::simulation::GpuSimulationEngine freshEngine;
    if (!freshEngine.initialize(graphicsDevice, freshWorld)) {
        resetEngine.shutdown();
        return false;
    }
    SDL_GPUCommandBuffer* resetCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (resetCommands == nullptr || !resetEngine.beginFrameSubmission(resetCommands, resetWorld)) {
        if (resetCommands != nullptr) {
            SDL_CancelGPUCommandBuffer(resetCommands);
        }
        freshEngine.shutdown();
        resetEngine.shutdown();
        return false;
    }
    const auto resetBound = resetEngine.cachedAtmosphereDynamicsSpeedBound();
    const auto freshBound = freshEngine.cachedAtmosphereDynamicsSpeedBound();
    const auto resetSchedule = resetEngine.planAtmosphereDynamicsChunkSchedule(resetWorld, 7200.0);
    const auto freshSchedule = freshEngine.planAtmosphereDynamicsChunkSchedule(freshWorld, 7200.0);
    engine::world::advanceWorldSimulationClock(resetWorld, 7200.0);
    ++resetWorld.completedSimulationSteps;
    if (!resetEngine.dispatchFrameSimulation(resetCommands, resetWorld, 7200.0, true)) {
        SDL_CancelGPUCommandBuffer(resetCommands);
        resetEngine.trackSubmittedFence(nullptr);
        freshEngine.shutdown();
        resetEngine.shutdown();
        return false;
    }
    submitSimulationFrame(resetCommands, resetEngine);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    resetEngine.pollCompletedReadbacks(resetWorld, true);
    const bool resetSynced = (resetWorld.completedSimulationSteps == 1ULL);
    const bool freshSynced =
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, freshEngine, freshWorld, 1, 7200.0);

    const double resetPostStepCourant = resetWorld.latestPlanetDiagnostics.atmosphereCourantFriedrichsLewyNumber;
    const double freshPostStepCourant = freshWorld.latestPlanetDiagnostics.atmosphereCourantFriedrichsLewyNumber;
    const double resetPostStepPeak = resetEngine.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond();
    const double freshPostStepPeak = freshEngine.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond();
    freshEngine.shutdown();
    resetEngine.shutdown();

    const bool passed =
        resetSynced && freshSynced && resetBound.observedMaximumWindSpeedMetersPerSecond == 0.0 &&
        std::abs(resetBound.requiredWindSpeedAllowanceMetersPerSecond - freshBound.requiredWindSpeedAllowanceMetersPerSecond) < 1.0e-12 &&
        resetSchedule.substepCount == freshSchedule.substepCount &&
        resetSchedule.totalRequiredSubstepCount == freshSchedule.totalRequiredSubstepCount &&
        std::abs(resetSchedule.substepDeltaSeconds - freshSchedule.substepDeltaSeconds) < 1.0e-12 &&
        std::abs(resetPostStepCourant - freshPostStepCourant) < 1.0e-9 &&
        std::abs(resetPostStepPeak - freshPostStepPeak) < 1.0e-6;
    std::printf(
        "[test-atmosphere-dynamics] reset equivalence (seed 38492): obsWind=%.1f/%.1f allow=%.1f/%.1f substeps=%u/%u postCourant=%.4f/%.4f postPeak=%.2f/%.2f\n",
        resetBound.observedMaximumWindSpeedMetersPerSecond, freshBound.observedMaximumWindSpeedMetersPerSecond,
        resetBound.requiredWindSpeedAllowanceMetersPerSecond, freshBound.requiredWindSpeedAllowanceMetersPerSecond,
        resetSchedule.totalRequiredSubstepCount, freshSchedule.totalRequiredSubstepCount,
        resetPostStepCourant, freshPostStepCourant, resetPostStepPeak, freshPostStepPeak
    );
    if (!passed) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (reset equivalence)\n");
    }
    return passed;
}

} // namespace

bool verifyAtmosphereTelemetryReplacementAndResetEquivalence(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyWindDecayTelemetryReplacement(graphicsDevice) &&
           verifyResetEquivalenceWithFreshInitialization(graphicsDevice);
}

} // namespace derivean::application::test::atmosphere
