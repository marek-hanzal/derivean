#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "LiveSimulationSchedulerTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifyLiveSchedulerResetRetry(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::world;
    namespace gpu = render::simulation;

    auto world = createInitialSimulationWorld(42ULL);
    gpu::GpuSimulationResources resources{};
    gpu::SurfaceRegionPersistenceState persistence{};
    if (!gpu::initializeGpuSimulationResources(graphicsDevice, world, resources)) {
        return false;
    }

    auto submitFrame = [&](double wallDeltaSeconds) {
        accumulateLiveSimulationTime(world, wallDeltaSeconds);
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        const bool simulationReady = gpu::beginFrameSubmission(commands, resources, persistence, world);
        const std::uint32_t scheduledSteps = simulationReady ? consumeDeterministicMicroStepCount(world) : 0U;
        const double stepDeltaSeconds = scheduledSteps > 0U ? kCanonicalMicroStepSeconds : 0.0;
        for (std::uint32_t stepIndex = 0; stepIndex < std::max(scheduledSteps, 1U); ++stepIndex) {
            if (scheduledSteps > 0U) {
                advanceWorldSimulationClock(world, stepDeltaSeconds);
                ++world.completedSimulationSteps;
            }
            gpu::dispatchFrameSimulation(
                commands, resources, persistence, world, stepDeltaSeconds,
                glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        const bool submitted = fence != nullptr;
        gpu::trackSubmittedFence(resources, persistence, fence, false, &world);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        return submitted;
    };

    auto submitWithRejectedReset = [&](double wallDeltaSeconds) {
        SDL_GPUTransferBuffer* uploadStagingBuffer = resources.planetUploadStagingBuffer;
        resources.planetUploadStagingBuffer = nullptr;
        const bool submitted = submitFrame(wallDeltaSeconds);
        resources.planetUploadStagingBuffer = uploadStagingBuffer;
        return submitted;
    };

    constexpr double stalledFrameSeconds = 0.25;
    constexpr double clockToleranceSeconds = 1.0e-12;
    const bool liveRejected = submitWithRejectedReset(stalledFrameSeconds) && world.requiresGpuPlanetReset &&
        world.elapsedSimulationSeconds == 0.0 && world.completedSimulationSteps == 0U &&
        world.microStepAccumulatorSeconds == stalledFrameSeconds;
    const double liveSecondsAfterRejectedReset = world.microStepAccumulatorSeconds;
    const bool liveRetried = submitFrame(0.0) && !world.requiresGpuPlanetReset &&
        world.completedSimulationSteps == 4U && resources.gpuPlanetCommittedStepCount == 4U &&
        std::abs(world.elapsedSimulationSeconds - 4.0 / 60.0) < clockToleranceSeconds &&
        std::abs(world.microStepAccumulatorSeconds + 4.0 / 60.0 - stalledFrameSeconds) < clockToleranceSeconds;

    resetSimulationWorld(world);
    accumulateLiveSimulationTime(world, stalledFrameSeconds);
    world.isSimulationPaused = true;
    world.pendingSingleStepCount = 1U;
    const bool manualRejected = submitWithRejectedReset(0.0) && world.requiresGpuPlanetReset &&
        world.pendingSingleStepCount == 1U && world.completedSimulationSteps == 0U &&
        world.microStepAccumulatorSeconds == stalledFrameSeconds;
    const bool manualRetried = submitFrame(0.0) && !world.requiresGpuPlanetReset &&
        world.pendingSingleStepCount == 0U && world.completedSimulationSteps == 1U &&
        resources.gpuPlanetCommittedStepCount == 1U && world.microStepAccumulatorSeconds == stalledFrameSeconds;

    gpu::releaseGpuSimulationResources(resources);
    const bool passed = liveRejected && liveRetried && manualRejected && manualRetried;
    std::printf(
        "[test-gpu] #157 reset rejected with valid fence: live retained=%.6fs, retry=%d | manual retained=%d retry=%d (%s)\n",
        liveSecondsAfterRejectedReset, liveRetried, manualRejected, manualRetried, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
