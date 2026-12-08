#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "planet/fn/TransferPlanetAtmosphereSnapshot.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test::atmosphere {

namespace {

struct RawGpuPlanetBuffers {
    std::vector<engine::gpu::GpuPlanetCellState> cells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> atmosphere;
};

bool downloadRawBuffers(
    const render::simulation::GpuSimulationResources& resources,
    RawGpuPlanetBuffers& outputBuffers
) {
    outputBuffers.cells.resize(resources.planetCellCount);
    outputBuffers.mantle.resize(resources.planetCellCount);
    outputBuffers.atmosphere.resize(resources.planetCellCount);
    return render::simulation::downloadPlanetStateMantleAndAtmosphereBlocking(
        resources,
        resources.activePlanetBufferIndex,
        resources.activePlanetAtmosphereBufferIndex,
        outputBuffers.cells.data(),
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState)),
        outputBuffers.mantle.data(),
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState)),
        outputBuffers.atmosphere.data(),
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereCellState))
    );
}

bool areRawBuffersBitIdentical(const RawGpuPlanetBuffers& first, const RawGpuPlanetBuffers& second) noexcept {
    return !first.cells.empty() &&
           first.cells.size() == second.cells.size() &&
           first.mantle.size() == second.mantle.size() &&
           first.atmosphere.size() == second.atmosphere.size() &&
           std::memcmp(first.cells.data(), second.cells.data(), first.cells.size() * sizeof(first.cells[0])) == 0 &&
           std::memcmp(first.mantle.data(), second.mantle.data(), first.mantle.size() * sizeof(first.mantle[0])) == 0 &&
           std::memcmp(
               first.atmosphere.data(), second.atmosphere.data(), first.atmosphere.size() * sizeof(first.atmosphere[0])
           ) == 0;
}

bool submitCommandBufferAndResolveValidFence(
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

bool verifyMidStepWorkingSlotMutationRollback(
    const render::device::GraphicsDevice& graphicsDevice,
    std::uint32_t microStepCount,
    std::uint32_t failingMicroStepIndex
) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 383ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = 400.0;
    options.referenceFluidDepthMeters = 1.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;

    engine::world::SimulationWorldState rollbackWorld = createAtmosphereContractWorld(options);
    engine::world::SimulationWorldState controlWorld = createAtmosphereContractWorld(options);
    render::simulation::GpuSimulationResources rollbackResources{};
    render::simulation::GpuSimulationResources controlResources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, rollbackWorld, rollbackResources) ||
        !render::simulation::initializeGpuSimulationResources(graphicsDevice, controlWorld, controlResources)) {
        render::simulation::releaseGpuSimulationResources(rollbackResources);
        render::simulation::releaseGpuSimulationResources(controlResources);
        return false;
    }

    RawGpuPlanetBuffers initialBuffers{};
    if (!downloadRawBuffers(rollbackResources, initialBuffers)) {
        render::simulation::releaseGpuSimulationResources(rollbackResources);
        render::simulation::releaseGpuSimulationResources(controlResources);
        return false;
    }
    const std::uint32_t initialPlanetSlot = rollbackResources.activePlanetBufferIndex;
    const std::uint32_t initialAtmosphereSlot = rollbackResources.activePlanetAtmosphereBufferIndex;
    const double initialAccumulatorSeconds =
        static_cast<double>(microStepCount) * engine::world::kCanonicalMicroStepSeconds;
    rollbackWorld.microStepAccumulatorSeconds = initialAccumulatorSeconds;
    controlWorld.microStepAccumulatorSeconds = initialAccumulatorSeconds;

    SDL_GPUCommandBuffer* rejectedCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    bool rejectedFrameReady = rejectedCommands != nullptr &&
        render::simulation::beginFrameSubmission(rejectedCommands, rollbackResources, rollbackWorld);
    const std::uint32_t consumedSteps =
        rejectedFrameReady ? engine::world::consumeDeterministicMicroStepCount(rollbackWorld) : 0U;
    bool failingStepAccepted = true;
    SDL_GPUBuffer* savedEdgeFluxBuffer = rollbackResources.planetAtmosphereEdgeFluxBuffer;
    if (rejectedFrameReady && consumedSteps == microStepCount) {
        for (std::uint32_t stepIndex = 0U; stepIndex < consumedSteps; ++stepIndex) {
            if (stepIndex == failingMicroStepIndex) {
                rollbackResources.planetAtmosphereEdgeFluxBuffer = nullptr;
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
                rollbackResources.planetAtmosphereEdgeFluxBuffer = savedEdgeFluxBuffer;
                break;
            }
            if (!accepted) {
                rejectedFrameReady = false;
                break;
            }
        }
    } else {
        rejectedFrameReady = false;
    }
    rollbackResources.planetAtmosphereEdgeFluxBuffer = savedEdgeFluxBuffer;
    const bool submittedRejectedFrame = rejectedCommands != nullptr &&
        submitCommandBufferAndResolveValidFence(graphicsDevice, rejectedCommands, rollbackResources);

    RawGpuPlanetBuffers postRejectionBuffers{};
    const bool syncedAfterRejection =
        rejectedFrameReady && !failingStepAccepted && submittedRejectedFrame &&
        downloadRawBuffers(rollbackResources, postRejectionBuffers) &&
        render::simulation::syncCurrentPlanetStateBlocking(rollbackResources, rollbackWorld);
    const double cellZeroRadiatedLedgerAfterRejection =
        rollbackWorld.currentPlanetState.atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter[0U];
    const bool atomicRollbackHeld =
        syncedAfterRejection &&
        rollbackResources.activePlanetBufferIndex == initialPlanetSlot &&
        rollbackResources.activePlanetAtmosphereBufferIndex == initialAtmosphereSlot &&
        rollbackWorld.completedSimulationSteps == 0ULL &&
        rollbackResources.gpuPlanetCommittedStepCount == 0ULL &&
        rollbackWorld.elapsedSimulationSeconds == 0.0 &&
        std::abs(rollbackWorld.microStepAccumulatorSeconds - initialAccumulatorSeconds) < 1.0e-12 &&
        cellZeroRadiatedLedgerAfterRejection == 0.0 &&
        areRawBuffersBitIdentical(initialBuffers, postRejectionBuffers);

    auto runCleanBatch = [&](render::simulation::GpuSimulationResources& resources,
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
        return submitCommandBufferAndResolveValidFence(graphicsDevice, commands, resources);
    };

    RawGpuPlanetBuffers retriedBuffers{};
    RawGpuPlanetBuffers controlBuffers{};
    const bool retryMatchesControl =
        atomicRollbackHeld &&
        runCleanBatch(rollbackResources, rollbackWorld) &&
        runCleanBatch(controlResources, controlWorld) &&
        downloadRawBuffers(rollbackResources, retriedBuffers) &&
        downloadRawBuffers(controlResources, controlBuffers) &&
        rollbackWorld.completedSimulationSteps == microStepCount &&
        controlWorld.completedSimulationSteps == microStepCount &&
        areRawBuffersBitIdentical(retriedBuffers, controlBuffers);

    render::simulation::releaseGpuSimulationResources(rollbackResources);
    render::simulation::releaseGpuSimulationResources(controlResources);
    if (!atomicRollbackHeld || !retryMatchesControl) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (mid-step rejection rollback steps=%u fail=%u): "
            "accepted=%d submitted=%d cell0Radiated=%.6f atomic=%d retry=%d\n",
            microStepCount, failingMicroStepIndex, failingStepAccepted ? 1 : 0, submittedRejectedFrame ? 1 : 0,
            cellZeroRadiatedLedgerAfterRejection, atomicRollbackHeld ? 1 : 0, retryMatchesControl ? 1 : 0
        );
        return false;
    }
    return true;
}

} // namespace

bool verifyAtmosphereDynamicsRejectionRollback(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyMidStepWorkingSlotMutationRollback(graphicsDevice, 1U, 0U) ||
        !verifyMidStepWorkingSlotMutationRollback(graphicsDevice, 3U, 2U) ||
        !verifyDesktopTelemetryPathRejectedStepAtomicity(graphicsDevice)) {
        return false;
    }
    std::printf(
        "[test-atmosphere-dynamics] mid-step rejection rollback (valid fence: 1-step & 3-microstep & desktop): "
        "cell0Radiated=0.00 restoredBitExact=1 retryBitExact=1\n"
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
