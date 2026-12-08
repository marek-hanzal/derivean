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

bool verifyQueuedRedirectTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayRedirectTiming& timing) {
    // Regression B (#74, #111 review): 120 trailing nearby redirects queued during a paused 1280-step replay
    // must keep redirect preparation, GPU dispatch+sync, and total frame time individually <= 30 ms.
    engine::world::SimulationWorldState redirectWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(redirectWorld, engine::camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine redirectEngine;
    if (!redirectEngine.initialize(graphicsDevice, redirectWorld)) {
        return false;
    }

    const auto siteADirection = redirectWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);
    engine::world::switchActiveViewMode(redirectWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(redirectWorld, siteBDirection);
    redirectEngine.preparePendingSurfaceTransition(redirectWorld);

    for (int batchStart = 0; batchStart < 1280; batchStart += 64) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int stepIndex = 0; stepIndex < 64; ++stepIndex) {
            const double dt = engine::world::consumeFrameSimulationDeltaSeconds(redirectWorld, 0.016);
            redirectEngine.dispatchFrameSimulation(cmd, redirectWorld, dt, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false);
        }
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    redirectWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(redirectWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(redirectWorld, siteADirection);
    redirectEngine.preparePendingSurfaceTransition(redirectWorld);

    int queuedRedirects = 0;
    while (redirectEngine.isSurfaceTransitionInProgress() && timing.frameCount < 1600) {
        if (queuedRedirects < 120) {
            const auto nextRedirectAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
                redirectWorld.planetGrid, redirectWorld.surfaceAnchor, 8.0, 0.0
            );
            engine::world::landAtPlanetDirection(redirectWorld, nextRedirectAnchor.anchorDirection);
            queuedRedirects += 1;
        }
        const auto frameStart = std::chrono::steady_clock::now();
        redirectEngine.preparePendingSurfaceTransition(redirectWorld);
        const auto prepEnd = std::chrono::steady_clock::now();

        const double consumedSeconds = engine::world::consumeFrameSimulationDeltaSeconds(redirectWorld, 0.0);
        const auto encodeStart = std::chrono::steady_clock::now();
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        redirectEngine.dispatchFrameSimulation(
            commandBuffer,
            redirectWorld,
            consumedSeconds,
            glm::vec3{0.0f, 2.0f, 0.0f},
            glm::vec3{0.0f, -0.5f, -0.866f},
            false
        );
        const std::uint32_t recordedEventsThisFrame = redirectEngine.lastRecordedReplayEventCount();
        const auto submitStart = std::chrono::steady_clock::now();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        const auto waitStart = std::chrono::steady_clock::now();
        if (fence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        }
        const auto trackStart = std::chrono::steady_clock::now();
        redirectEngine.trackSubmittedFence(fence, false);
        const auto frameEnd = std::chrono::steady_clock::now();

        const double prepMs = std::chrono::duration<double, std::milli>(prepEnd - frameStart).count();
        const double encodeMs = std::chrono::duration<double, std::milli>(submitStart - encodeStart).count();
        const double submitMs = std::chrono::duration<double, std::milli>(waitStart - submitStart).count();
        const double waitMs = std::chrono::duration<double, std::milli>(trackStart - waitStart).count();
        const double trackMs = std::chrono::duration<double, std::milli>(frameEnd - trackStart).count();
        const double gpuStepMs = std::chrono::duration<double, std::milli>(frameEnd - prepEnd).count();
        const double totalFrameMs = std::chrono::duration<double, std::milli>(frameEnd - frameStart).count();
        timing.worstPreparationMilliseconds = std::max(timing.worstPreparationMilliseconds, prepMs);
        timing.worstGpuStepMilliseconds = std::max(timing.worstGpuStepMilliseconds, gpuStepMs);
        if (totalFrameMs > timing.worstFrameMilliseconds) {
            timing.worstFrameMilliseconds = totalFrameMs;
            timing.worstFrameIndex = timing.frameCount;
            timing.worstFrameEventCount = recordedEventsThisFrame;
            timing.worstFrameEncodeMilliseconds = encodeMs;
            timing.worstFrameSubmitMilliseconds = submitMs;
            timing.worstFrameWaitMilliseconds = waitMs;
            timing.worstFrameTrackMilliseconds = trackMs;
        }
        timing.frameCount += 1;
    }
    const bool completedCleanly =
        !redirectEngine.isSurfaceTransitionInProgress() &&
        redirectWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
    redirectEngine.shutdown();
    if (!completedCleanly || queuedRedirects != 120) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#74 120-redirect replay): completed=%d redirects=%d frames=%d\n",
            completedCleanly ? 1 : 0, queuedRedirects, timing.frameCount
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
