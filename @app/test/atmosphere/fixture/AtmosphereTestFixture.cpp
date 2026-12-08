#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "runner/fn/SubmitSimulationFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>

namespace derivean::application::test::atmosphere {

engine::world::SimulationWorldState createAtmosphereContractWorld(
    const AtmosphereWorldOptions& options
) {
    engine::world::SimulationWorldState worldState =
        engine::world::createInitialSimulationWorld(options.randomSeed);
    worldState.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    worldState.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    worldState.planetConfiguration.initialMeanTemperatureKelvin = options.initialMeanTemperatureKelvin;
    worldState.planetConfiguration.referenceFluidDepthMeters = options.referenceFluidDepthMeters;
    worldState.planetConfiguration.primaryFluidMaterial = options.primaryFluidMaterial;
    worldState.planetConfiguration.enableRadiativeCoolingToSpace = options.enableRadiativeCoolingToSpace;
    worldState.planetConfiguration.spaceBackgroundTemperatureKelvin = options.spaceBackgroundTemperatureKelvin;
    worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation = options.enableSolarInsolation;
    worldState.planetConfiguration.astronomyConfiguration.enableTidalSpinEvolution = options.enableTidalSpinEvolution;
    worldState.planetConfiguration.astronomyConfiguration.axialObliquityRadians = options.axialObliquityRadians;
    worldState.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter =
        options.presentSolarConstantWattsPerSquareMeter;
    worldState.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = options.enableRadiogenicDecay;
    worldState.planetConfiguration.atmosphereConfiguration = options.atmosphereConfiguration;

    simulation::planet::PlanetPhysicsToggles physicsToggles{};
    physicsToggles.enableCoolingAndConductiveCrust = options.enableInteriorGeothermalHeat;
    physicsToggles.enableMantleConvectionAndPlumes = options.enableMantleConvectionAndPlumes;
    physicsToggles.enableDifferentiationAndIsostasy = options.enableDifferentiationAndIsostasy;
    physicsToggles.enableSurfaceOceanCondensation = false;
    physicsToggles.enablePlanetaryAtmosphere = options.enablePlanetaryAtmosphere;
    simulation::planet::applyPlanetPhysicsToggles(worldState.planetConfiguration, physicsToggles);

    worldState.initialPlanetState = simulation::planet::initializePlanetState(
        worldState.planetGrid, worldState.planetConfiguration
    );
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState
    );
    if (options.initialEpochYears > 0.0) {
        engine::world::setWorldSimulationClockSeconds(
            worldState, options.initialEpochYears * julianYearSeconds, 0.0
        );
    }
    return worldState;
}

bool advanceLiveGpuStepsAndSync(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    int stepCount,
    double stepDeltaSeconds
) {
    constexpr int maximumStepsPerCommandBuffer = 60;
    for (int batchStart = 0; batchStart < stepCount; batchStart += maximumStepsPerCommandBuffer) {
        const int batchEnd = std::min(batchStart + maximumStepsPerCommandBuffer, stepCount);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        for (int stepIndex = batchStart; stepIndex < batchEnd; ++stepIndex) {
            const double consumedSeconds =
                engine::world::consumeFrameSimulationDeltaSeconds(worldState, stepDeltaSeconds);
            if (!simulationEngine.dispatchFrameSimulation(commandBuffer, worldState, consumedSeconds, false)) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                simulationEngine.trackSubmittedFence(nullptr);
                return false;
            }
        }
        submitSimulationFrame(commandBuffer, simulationEngine);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    return simulationEngine.syncCurrentPlanetStateBlocking(worldState);
}

bool advanceAtmosphereDynamicsStepsAndSync(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    int stepCount,
    double stepDeltaSeconds
) {
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        engine::world::advanceWorldSimulationClock(worldState, stepDeltaSeconds);
        ++worldState.completedSimulationSteps;
        if (!simulationEngine.dispatchFrameSimulation(commandBuffer, worldState, stepDeltaSeconds, false)) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            simulationEngine.trackSubmittedFence(nullptr);
            return false;
        }
        submitSimulationFrame(commandBuffer, simulationEngine);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    return simulationEngine.syncCurrentPlanetStateBlocking(worldState);
}

bool advanceRadiativeTimeJumpsAndSync(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    int jumpCount,
    double jumpDeltaSeconds
) {
    for (int jumpIndex = 0; jumpIndex < jumpCount; ++jumpIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        if (!simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, jumpDeltaSeconds)) {
            submitSimulationFrame(commandBuffer, simulationEngine);
            return false;
        }
        submitSimulationFrame(commandBuffer, simulationEngine);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    return simulationEngine.syncCurrentPlanetStateBlocking(worldState);
}

bool advanceOrbitalWarpYearsAndSync(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double durationYears,
    std::uint32_t maximumMacroStepsPerFrame
) {
    engine::world::queueOrbitalTimeWarpDuration(worldState, durationYears * julianYearSeconds);
    while (engine::world::remainingOrbitalTimeJumpSeconds(worldState) > 1.0e-6) {
        const double remainingBeforeDispatch = engine::world::remainingOrbitalTimeJumpSeconds(worldState);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        const std::uint32_t dispatchedSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(
            commandBuffer, worldState, maximumMacroStepsPerFrame
        );
        submitSimulationFrame(commandBuffer, simulationEngine);
        if (dispatchedSteps == 0U ||
            engine::world::remainingOrbitalTimeJumpSeconds(worldState) >= remainingBeforeDispatch) {
            return false;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    return simulationEngine.syncCurrentPlanetStateBlocking(worldState);
}

double computeSurfaceAndAtmosphereNormalizedEnergyResidual(
    const engine::world::SimulationWorldState& worldState
) noexcept {
    const auto& initial = worldState.initialPlanetState;
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const auto& interiorConfiguration = worldState.planetConfiguration.interiorConfiguration;
    const bool interiorCoupled =
        (interiorConfiguration.enableInteriorGeothermalHeat || interiorConfiguration.enableRadiogenicDecay) &&
        initial.initialTotalMantleEnergyJoules > 0.0;

    const double surfaceDeltaJoules =
        diagnostics.totalThermalEnergyJoules - initial.initialTotalThermalEnergyJoules;
    const double atmosphereDeltaJoules =
        (diagnostics.totalLowerAtmosphereThermalEnergyJoules -
         initial.initialTotalLowerAtmosphereThermalEnergyJoules) +
        (diagnostics.totalUpperAtmosphereThermalEnergyJoules -
         initial.initialTotalUpperAtmosphereThermalEnergyJoules) +
        (diagnostics.totalAtmosphereKineticEnergyJoules -
         initial.initialTotalAtmosphereKineticEnergyJoules) +
        (diagnostics.totalAtmosphereSurfaceGeopotentialEnergyJoules -
         initial.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules) -
        diagnostics.totalOutgassedAtmosphereEnergyJoules -
        diagnostics.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules -
        diagnostics.totalAtmosphereSurfaceGeopotentialWorkJoules;
    const double interiorResidualJoules = interiorCoupled
        ? (diagnostics.totalMantleEnergyDeltaJoules - diagnostics.totalRadiogenicEnergyJoules)
        : 0.0;
    const double totalResidualJoules =
        surfaceDeltaJoules +
        atmosphereDeltaJoules +
        interiorResidualJoules +
        diagnostics.totalRadiatedEnergyJoules -
        diagnostics.totalAbsorbedSolarEnergyJoules;

    const double normalizationScaleJoules = std::max(
        1.0,
        initial.initialTotalThermalEnergyJoules +
            initial.initialTotalLowerAtmosphereThermalEnergyJoules +
            initial.initialTotalUpperAtmosphereThermalEnergyJoules +
            initial.initialTotalAtmosphereKineticEnergyJoules +
            std::max(initial.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules, 0.0) +
            diagnostics.totalOutgassedAtmosphereEnergyJoules +
            std::max(diagnostics.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules, 0.0)
    );
    return totalResidualJoules / normalizationScaleJoules;
}

} // namespace derivean::application::test::atmosphere
