#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "planet/fn/TransferPlanetAtmosphereSnapshot.hpp"
#include "planet/fn/TransferPlanetAtmosphereTracerSnapshot.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

bool downloadFourBuffersFromResources(
    const render::simulation::GpuSimulationResources& resources,
    FourBufferGpuSnapshot& outputSnapshot
) {
    outputSnapshot.cells.resize(resources.planetCellCount);
    outputSnapshot.mantle.resize(resources.planetCellCount);
    outputSnapshot.atmosphere.resize(resources.planetCellCount);
    outputSnapshot.tracer.resize(resources.planetCellCount);
    return render::simulation::downloadPlanetStateMantleAndAtmosphereBlocking(
               resources,
               resources.activePlanetBufferIndex,
               resources.activePlanetAtmosphereBufferIndex,
               outputSnapshot.cells.data(),
               resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState)),
               outputSnapshot.mantle.data(),
               resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState)),
               outputSnapshot.atmosphere.data(),
               resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereCellState))
           ) &&
           render::simulation::downloadPlanetAtmosphereTracerStateBlocking(
               resources,
               resources.activePlanetAtmosphereTracerBufferIndex,
               outputSnapshot.tracer.data(),
               resources.planetCellCount *
                   static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereTracerCellState))
           );
}

bool submitCommandBufferWithValidFence(
    const render::device::GraphicsDevice& graphicsDevice,
    SDL_GPUCommandBuffer* commandBuffer,
    render::simulation::GpuSimulationResources& resources
) {
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        render::simulation::resolveGpuFrameSubmissionFence(resources, nullptr, true);
        return false;
    }
    const bool waited = SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
    render::simulation::resolveGpuFrameSubmissionFence(resources, fence, true);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    return waited;
}

bool verifyTracerMidStepRejectionScenario(
    const render::device::GraphicsDevice& graphicsDevice,
    bool enableAtmosphericDynamics,
    std::uint32_t microStepCount,
    std::uint32_t failingMicroStepIndex
) {
    AtmosphereWorldOptions options{};
    options.randomSeed = enableAtmosphericDynamics ? 3862ULL : 3863ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 320.0;
    options.referenceFluidDepthMeters = 25.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = enableAtmosphericDynamics;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;

    engine::world::SimulationWorldState rollbackWorld = createAtmosphereContractWorld(options);
    engine::world::SimulationWorldState controlWorld = createAtmosphereContractWorld(options);
    seedLocalizedEruptionPlume(rollbackWorld);
    seedLocalizedEruptionPlume(controlWorld);

    render::simulation::GpuSimulationResources rollbackResources{};
    render::simulation::GpuSimulationResources controlResources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, rollbackWorld, rollbackResources) ||
        !render::simulation::initializeGpuSimulationResources(graphicsDevice, controlWorld, controlResources)) {
        render::simulation::releaseGpuSimulationResources(rollbackResources);
        render::simulation::releaseGpuSimulationResources(controlResources);
        return false;
    }

    FourBufferGpuSnapshot initialSnapshot{};
    if (!downloadFourBuffersFromResources(rollbackResources, initialSnapshot)) {
        render::simulation::releaseGpuSimulationResources(rollbackResources);
        render::simulation::releaseGpuSimulationResources(controlResources);
        return false;
    }
    const std::uint32_t initialPlanetSlot = rollbackResources.activePlanetBufferIndex;
    const std::uint32_t initialAtmosphereSlot = rollbackResources.activePlanetAtmosphereBufferIndex;
    const std::uint32_t initialTracerSlot = rollbackResources.activePlanetAtmosphereTracerBufferIndex;
    const double initialAccumulatorSeconds =
        static_cast<double>(microStepCount) * engine::world::kCanonicalMicroStepSeconds;
    rollbackWorld.microStepAccumulatorSeconds = initialAccumulatorSeconds;
    controlWorld.microStepAccumulatorSeconds = initialAccumulatorSeconds;

    SDL_GPUCommandBuffer* rejectedCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    bool frameReady = rejectedCommands != nullptr &&
        render::simulation::beginFrameSubmission(rejectedCommands, rollbackResources, rollbackWorld);
    const std::uint32_t consumedSteps =
        frameReady ? engine::world::consumeDeterministicMicroStepCount(rollbackWorld) : 0U;
    bool failingStepAccepted = true;
    SDL_GPUBuffer* savedTracerLimiterBuffer = rollbackResources.planetAtmosphereTracerLimiterBuffer;
    if (frameReady && consumedSteps == microStepCount) {
        for (std::uint32_t stepIndex = 0U; stepIndex < consumedSteps; ++stepIndex) {
            if (stepIndex == failingMicroStepIndex) {
                rollbackResources.planetAtmosphereTracerLimiterBuffer = nullptr;
            }
            engine::world::advanceWorldSimulationClock(rollbackWorld, engine::world::kCanonicalMicroStepSeconds);
            rollbackWorld.completedSimulationSteps += 1ULL;
            const bool accepted = render::simulation::dispatchFrameSimulation(
                rejectedCommands,
                rollbackResources,
                rollbackWorld,
                engine::world::kCanonicalMicroStepSeconds,
                stepIndex + 1U == consumedSteps
            );
            if (stepIndex == failingMicroStepIndex) {
                failingStepAccepted = accepted;
                rollbackResources.planetAtmosphereTracerLimiterBuffer = savedTracerLimiterBuffer;
                break;
            }
            if (!accepted) {
                frameReady = false;
                break;
            }
        }
    } else {
        frameReady = false;
    }
    rollbackResources.planetAtmosphereTracerLimiterBuffer = savedTracerLimiterBuffer;
    const bool submittedRejectedFrame = rejectedCommands != nullptr &&
        submitCommandBufferWithValidFence(graphicsDevice, rejectedCommands, rollbackResources);

    FourBufferGpuSnapshot postRejectionSnapshot{};
    const bool syncedAfterRejection =
        frameReady && !failingStepAccepted && submittedRejectedFrame &&
        downloadFourBuffersFromResources(rollbackResources, postRejectionSnapshot) &&
        render::simulation::syncCurrentPlanetStateBlocking(rollbackResources, rollbackWorld);
    const bool atomicRollbackHeld =
        syncedAfterRejection &&
        rollbackResources.activePlanetBufferIndex == initialPlanetSlot &&
        rollbackResources.activePlanetAtmosphereBufferIndex == initialAtmosphereSlot &&
        rollbackResources.activePlanetAtmosphereTracerBufferIndex == initialTracerSlot &&
        rollbackWorld.completedSimulationSteps == 0ULL &&
        rollbackResources.gpuPlanetCommittedStepCount == 0ULL &&
        rollbackWorld.elapsedSimulationSeconds == 0.0 &&
        std::abs(rollbackWorld.microStepAccumulatorSeconds - initialAccumulatorSeconds) < 1.0e-12 &&
        rollbackWorld.latestPlanetDiagnostics.totalAtmosphereTracerSourceMassKilograms == 0.0 &&
        snapshotsBitIdentical(initialSnapshot, postRejectionSnapshot);

    const auto runCleanBatch = [&](render::simulation::GpuSimulationResources& resources,
                                   engine::world::SimulationWorldState& world) {
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr || !render::simulation::beginFrameSubmission(commands, resources, world)) {
            if (commands != nullptr) {
                SDL_CancelGPUCommandBuffer(commands);
            }
            return false;
        }
        const std::uint32_t steps = engine::world::consumeDeterministicMicroStepCount(world);
        for (std::uint32_t stepIndex = 0U; stepIndex < steps; ++stepIndex) {
            engine::world::advanceWorldSimulationClock(world, engine::world::kCanonicalMicroStepSeconds);
            world.completedSimulationSteps += 1ULL;
            if (!render::simulation::dispatchFrameSimulation(
                    commands, resources, world, engine::world::kCanonicalMicroStepSeconds, stepIndex + 1U == steps
                )) {
                SDL_CancelGPUCommandBuffer(commands);
                return false;
            }
        }
        return submitCommandBufferWithValidFence(graphicsDevice, commands, resources);
    };

    FourBufferGpuSnapshot retriedSnapshot{};
    FourBufferGpuSnapshot controlSnapshot{};
    const bool retryBitExact =
        atomicRollbackHeld &&
        runCleanBatch(rollbackResources, rollbackWorld) &&
        runCleanBatch(controlResources, controlWorld) &&
        downloadFourBuffersFromResources(rollbackResources, retriedSnapshot) &&
        downloadFourBuffersFromResources(controlResources, controlSnapshot) &&
        rollbackWorld.completedSimulationSteps == microStepCount &&
        controlWorld.completedSimulationSteps == microStepCount &&
        snapshotsBitIdentical(retriedSnapshot, controlSnapshot);

    render::simulation::releaseGpuSimulationResources(rollbackResources);
    render::simulation::releaseGpuSimulationResources(controlResources);
    if (!atomicRollbackHeld || !retryBitExact) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (mid-step rejection dynamics=%d steps=%u fail=%u): "
            "accepted=%d submitted=%d atomic=%d retry=%d\n",
            enableAtmosphericDynamics ? 1 : 0, microStepCount, failingMicroStepIndex,
            failingStepAccepted ? 1 : 0, submittedRejectedFrame ? 1 : 0,
            atomicRollbackHeld ? 1 : 0, retryBitExact ? 1 : 0
        );
        return false;
    }
    return true;
}

} // namespace

bool verifyAtmosphereTracerRejectionRollback(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyTracerMidStepRejectionScenario(graphicsDevice, true, 3U, 2U) ||
        !verifyTracerMidStepRejectionScenario(graphicsDevice, false, 1U, 0U)) {
        return false;
    }
    std::printf(
        "[test-atmosphere-tracer] mid-step tracer rejection rollback (valid fence, dynamics & column-only): "
        "restoredBitExact=1 retryBitExact=1\n"
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
