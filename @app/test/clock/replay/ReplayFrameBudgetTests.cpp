#include "clock/replay/BudgetedReplayScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyReplayFrameBudget(const render::device::GraphicsDevice& graphicsDevice) {
    // Regression F (#130 supplemental audit):
    // 1. Short paused landing (<= 5 pending physics events) must obey the same adaptive paused physics
    //    budget instead of bypassing it in a synchronous 5-event preparePendingSurfaceTransition burst.
    // 2. A live desktop frame recording 3 microsteps onto ONE command buffer must share a single
    //    5-event replay budget across all 3 microsteps (never 15) and bind the exact cumulative
    //    physics-event count to that submission's GPU fence timing sample.
    // F1: Short paused landing (5 pending physics events under default 2.5 ms/event estimate -> budget 1).
    engine::world::SimulationWorldState shortPausedWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(shortPausedWorld, engine::camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine shortPausedEngine;
    if (!shortPausedEngine.initialize(graphicsDevice, shortPausedWorld)) {
        return false;
    }
    const auto siteADirection = shortPausedWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);
    engine::world::switchActiveViewMode(shortPausedWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(shortPausedWorld, siteBDirection);
    shortPausedEngine.preparePendingSurfaceTransition(shortPausedWorld);

    {
        SDL_GPUCommandBuffer* batchCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int stepIndex = 0; stepIndex < 5; ++stepIndex) {
            const double stepDelta = engine::world::consumeFrameSimulationDeltaSeconds(shortPausedWorld, 0.016);
            shortPausedEngine.dispatchFrameSimulation(
                batchCommandBuffer, shortPausedWorld, stepDelta, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
            );
        }
        SDL_SubmitGPUCommandBuffer(batchCommandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    shortPausedWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(shortPausedWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(shortPausedWorld, siteADirection);
    shortPausedEngine.preparePendingSurfaceTransition(shortPausedWorld);

    const bool stayedBudgetedAfterShortPausedPrepare =
        shortPausedEngine.isSurfaceTransitionInProgress() &&
        shortPausedWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;
    std::uint32_t firstPausedFramePhysicsEvents = 0U;
    int shortPausedFrames = 0;
    while (shortPausedEngine.isSurfaceTransitionInProgress() && shortPausedFrames < 20) {
        shortPausedEngine.pollCompletedReadbacks(shortPausedWorld, false);
        shortPausedEngine.preparePendingSurfaceTransition(shortPausedWorld);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        shortPausedEngine.dispatchFrameSimulation(
            commandBuffer, shortPausedWorld, 0.0, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
        );
        const std::uint32_t framePhysicsEvents = shortPausedEngine.lastRecordedReplayPhysicsEventCount();
        if (firstPausedFramePhysicsEvents == 0U && framePhysicsEvents > 0U) {
            firstPausedFramePhysicsEvents = framePhysicsEvents;
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        }
        shortPausedEngine.trackSubmittedFence(fence, false, &shortPausedWorld);
        shortPausedFrames += 1;
    }
    const bool shortPausedCompleted =
        !shortPausedEngine.isSurfaceTransitionInProgress() &&
        shortPausedWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
    shortPausedEngine.shutdown();

    if (!stayedBudgetedAfterShortPausedPrepare ||
        firstPausedFramePhysicsEvents != 1U ||
        !shortPausedCompleted) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#130 F1 short paused landing): stayedBudgeted=%d firstPhysicsEvents=%u completed=%d frames=%d\n",
            stayedBudgetedAfterShortPausedPrepare ? 1 : 0,
            firstPausedFramePhysicsEvents,
            shortPausedCompleted ? 1 : 0,
            shortPausedFrames
        );
        return false;
    }

    // F2: Live 3-microstep frame sharing ONE commandBuffer must cap total replay work at 5 (never 15)
    // and report exact cumulative physics-event count as the submission's timing denominator.
    engine::world::SimulationWorldState multiMicroWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(multiMicroWorld, engine::camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine multiMicroEngine;
    if (!multiMicroEngine.initialize(graphicsDevice, multiMicroWorld)) {
        return false;
    }
    engine::world::switchActiveViewMode(multiMicroWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(multiMicroWorld, siteBDirection);
    multiMicroEngine.preparePendingSurfaceTransition(multiMicroWorld);

    {
        SDL_GPUCommandBuffer* batchCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int stepIndex = 0; stepIndex < 64; ++stepIndex) {
            const double stepDelta = engine::world::consumeFrameSimulationDeltaSeconds(multiMicroWorld, 0.016);
            multiMicroEngine.dispatchFrameSimulation(
                batchCommandBuffer, multiMicroWorld, stepDelta, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
            );
        }
        SDL_SubmitGPUCommandBuffer(batchCommandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    engine::world::switchActiveViewMode(multiMicroWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(multiMicroWorld, siteADirection);
    multiMicroEngine.preparePendingSurfaceTransition(multiMicroWorld);

    // Run two consecutive 3-microstep frames on ONE commandBuffer each; every frame must cap total
    // replay work at 5 events (never 15) and bind the exact cumulative physics-event count to that
    // submission's GPU fence timing sample.
    const std::uint64_t samplesBeforeMultiMicro = multiMicroEngine.completedReplayTimingSampleCount();
    std::uint32_t multiMicroTotalEvents = 0U;
    std::uint32_t multiMicroPhysicsEvents = 0U;
    for (int multiFrame = 0; multiFrame < 2; ++multiFrame) {
        SDL_GPUCommandBuffer* multiCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int microStep = 0; microStep < 3; ++microStep) {
            multiMicroWorld.elapsedSimulationSeconds += 1.0 / 60.0;
            multiMicroWorld.completedSimulationSteps += 1ULL;
            multiMicroEngine.dispatchFrameSimulation(
                multiCommandBuffer, multiMicroWorld, 1.0 / 60.0, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
            );
        }
        multiMicroTotalEvents = multiMicroEngine.lastRecordedReplayEventCount();
        multiMicroPhysicsEvents = multiMicroEngine.lastRecordedReplayPhysicsEventCount();
        SDL_GPUFence* multiFence = SDL_SubmitGPUCommandBufferAndAcquireFence(multiCommandBuffer);
        multiMicroEngine.trackSubmittedFence(multiFence, false, &multiMicroWorld);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        multiMicroEngine.pollCompletedReadbacks(multiMicroWorld, false);
        if (multiMicroTotalEvents != 5U || multiMicroPhysicsEvents != 5U) {
            multiMicroEngine.shutdown();
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#130 F2 3-microstep shared budget frame=%d): total=%u physics=%u\n",
                multiFrame,
                multiMicroTotalEvents,
                multiMicroPhysicsEvents
            );
            return false;
        }
    }
    const std::uint64_t samplesAfterMultiMicro = multiMicroEngine.completedReplayTimingSampleCount();
    multiMicroEngine.shutdown();

    if (samplesAfterMultiMicro != samplesBeforeMultiMicro + 2ULL) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#130 F2 3-microstep timing samples): samples=%llu->%llu\n",
            static_cast<unsigned long long>(samplesBeforeMultiMicro),
            static_cast<unsigned long long>(samplesAfterMultiMicro)
        );
        return false;
    }
    std::printf(
        "[test-gpu] #130 shared frame budget: shortPaused(stayedBudgeted=1 firstPhysics=%u frames=%d) | live3Microsteps(total=%u/5 physics=%u/5 samples=%llu->%llu)\n",
        firstPausedFramePhysicsEvents,
        shortPausedFrames,
        multiMicroTotalEvents,
        multiMicroPhysicsEvents,
        static_cast<unsigned long long>(samplesBeforeMultiMicro),
        static_cast<unsigned long long>(samplesAfterMultiMicro)
    );
    return true;
}

} // namespace derivean::application::test::replay_contract
