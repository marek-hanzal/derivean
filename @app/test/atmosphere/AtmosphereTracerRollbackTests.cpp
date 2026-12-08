#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

bool executeDynamicsFrameWithReadback(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!simulationEngine.beginFrameSubmission(commandBuffer, worldState)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr);
        return false;
    }
    engine::world::advanceWorldSimulationClock(worldState, stepDeltaSeconds);
    ++worldState.completedSimulationSteps;
    if (!simulationEngine.dispatchFrameSimulation(commandBuffer, worldState, stepDeltaSeconds, true)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr);
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence);
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return fence != nullptr && !simulationEngine.hasUnresolvedFrameSubmission();
}

} // namespace

bool verifyAtmosphereTracerNullFenceRollback(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3860ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 320.0;
    options.referenceFluidDepthMeters = 25.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;

    engine::world::SimulationWorldState controlWorld = createAtmosphereContractWorld(options);
    engine::world::SimulationWorldState rollbackWorld = createAtmosphereContractWorld(options);
    seedLocalizedEruptionPlume(controlWorld);
    seedLocalizedEruptionPlume(rollbackWorld);

    render::simulation::GpuSimulationEngine controlEngine;
    render::simulation::GpuSimulationEngine rollbackEngine;
    if (!controlEngine.initialize(graphicsDevice, controlWorld) ||
        !rollbackEngine.initialize(graphicsDevice, rollbackWorld)) {
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }

    if (!executeDynamicsFrameWithReadback(graphicsDevice, controlEngine, controlWorld, 3600.0) ||
        !executeDynamicsFrameWithReadback(graphicsDevice, rollbackEngine, rollbackWorld, 3600.0)) {
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }

    FourBufferGpuSnapshot committedSnapshot{};
    const SDL_GPUBuffer* committedTracerBuffer = rollbackEngine.activePlanetAtmosphereTracerBuffer();
    if (!downloadAllFourPlanetBuffers(rollbackEngine, committedSnapshot)) {
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }

    // Record and execute a multi-substep tracer dynamics frame, then inject #299 null-fence failure.
    SDL_GPUCommandBuffer* discardedCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (discardedCommands == nullptr || !rollbackEngine.beginFrameSubmission(discardedCommands, rollbackWorld)) {
        if (discardedCommands != nullptr) {
            SDL_CancelGPUCommandBuffer(discardedCommands);
            rollbackEngine.trackSubmittedFence(nullptr);
        }
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }
    engine::world::advanceWorldSimulationClock(rollbackWorld, 14400.0);
    ++rollbackWorld.completedSimulationSteps;
    if (!rollbackEngine.dispatchFrameSimulation(discardedCommands, rollbackWorld, 14400.0, true)) {
        SDL_CancelGPUCommandBuffer(discardedCommands);
        rollbackEngine.trackSubmittedFence(nullptr);
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }
    SDL_GPUFence* discardedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(discardedCommands);
    const bool discardedExecuted =
        discardedFence != nullptr && SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &discardedFence, 1U);
    if (discardedFence != nullptr) {
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), discardedFence);
    }
    rollbackEngine.trackSubmittedFence(nullptr);

    FourBufferGpuSnapshot restoredSnapshot{};
    const bool restoredExact =
        discardedExecuted &&
        rollbackEngine.activePlanetAtmosphereTracerBuffer() == committedTracerBuffer &&
        downloadAllFourPlanetBuffers(rollbackEngine, restoredSnapshot) &&
        snapshotsBitIdentical(committedSnapshot, restoredSnapshot);

    const bool retryExecuted =
        restoredExact &&
        executeDynamicsFrameWithReadback(graphicsDevice, controlEngine, controlWorld, 14400.0) &&
        executeDynamicsFrameWithReadback(graphicsDevice, rollbackEngine, rollbackWorld, 14400.0);

    FourBufferGpuSnapshot controlAfterRetry{};
    FourBufferGpuSnapshot rollbackAfterRetry{};
    const bool retryExact =
        retryExecuted &&
        downloadAllFourPlanetBuffers(controlEngine, controlAfterRetry) &&
        downloadAllFourPlanetBuffers(rollbackEngine, rollbackAfterRetry) &&
        snapshotsBitIdentical(controlAfterRetry, rollbackAfterRetry);
    controlEngine.shutdown();
    rollbackEngine.shutdown();

    if (!restoredExact || !retryExact) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (#299 tracer rollback): restoredExact=%d retryExact=%d\n",
            restoredExact ? 1 : 0, retryExact ? 1 : 0
        );
        return false;
    }

    std::printf("[test-atmosphere-tracer] #299 tracer null-fence rollback: restoredBitExact=1 retryBitExact=1\n");
    return true;
}

} // namespace derivean::application::test::atmosphere
