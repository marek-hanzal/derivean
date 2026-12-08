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

bool verifyReplayFenceTiming(const render::device::GraphicsDevice& graphicsDevice) {
    // Regression E (#130 review): Desktop asynchronous fence submission order must:
    //  - delayMode=0 (immediate poll): record all per-submission GPU timing samples cleanly;
    //  - delayMode=1 (post-registration +16.667 ms VSync wait): exclude post-completion host wait;
    //  - delayMode=2 (pre-registration +16.667 ms wait / D3D12 blocking Present returning an already-
    //    signaled fence): never treat unknown pre-registration host wait as GPU physics duration.
    // All three modes are verified both with and without a shared planet diagnostics readback fence.
    for (int modeIndex = 0; modeIndex < 2; ++modeIndex) {
        const bool includePlanetReadback = (modeIndex == 1);

        for (int delayModeIndex = 0; delayModeIndex < 3; ++delayModeIndex) {
            const bool simulatePostRegistrationVsyncWait = (delayModeIndex == 1);
            const bool simulatePreRegistrationHostWait = (delayModeIndex == 2);
            engine::world::SimulationWorldState asyncWorld = engine::world::createInitialSimulationWorld(42ULL);
            engine::world::switchActiveViewMode(asyncWorld, engine::camera::ViewMode::SurfaceVoxels);
            render::simulation::GpuSimulationEngine asyncEngine;
            if (!asyncEngine.initialize(graphicsDevice, asyncWorld)) {
                return false;
            }
            const auto siteADirection = asyncWorld.surfaceAnchor.anchorDirection;
            const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);
            engine::world::switchActiveViewMode(asyncWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(asyncWorld, siteBDirection);
            asyncEngine.preparePendingSurfaceTransition(asyncWorld);

            for (int batchStart = 0; batchStart < 256; batchStart += 64) {
                SDL_GPUCommandBuffer* batchCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                for (int stepIndex = 0; stepIndex < 64; ++stepIndex) {
                    const double stepDelta = engine::world::consumeFrameSimulationDeltaSeconds(asyncWorld, 0.016);
                    asyncEngine.dispatchFrameSimulation(
                        batchCommandBuffer, asyncWorld, stepDelta, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
                    );
                }
                SDL_SubmitGPUCommandBuffer(batchCommandBuffer);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

            asyncWorld.isSimulationPaused = true;
            engine::world::switchActiveViewMode(asyncWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(asyncWorld, siteADirection);
            asyncEngine.preparePendingSurfaceTransition(asyncWorld);

            std::uint64_t expectedPhysicsFrames = 0ULL;
            std::uint64_t totalEventsAdvanced = 0ULL;
            const double initialEstimateMilliseconds = asyncEngine.smoothedReplayMillisecondsPerPhysicsEvent();
            double actualGpuReferenceEstimateMilliseconds = initialEstimateMilliseconds;
            std::array<double, 3> recentActualGpuSamples{
                initialEstimateMilliseconds,
                initialEstimateMilliseconds,
                initialEstimateMilliseconds
            };
            std::uint64_t actualGpuSampleCount = 0ULL;

            for (int frameIndex = 0; frameIndex < 32 && asyncEngine.isSurfaceTransitionInProgress(); ++frameIndex) {
                asyncEngine.pollCompletedReadbacks(asyncWorld, false);
                asyncEngine.preparePendingSurfaceTransition(asyncWorld);
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                const auto gpuWorkStart = std::chrono::steady_clock::now();
                asyncEngine.dispatchFrameSimulation(
                    commandBuffer,
                    asyncWorld,
                    0.0,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -0.5f, -0.866f},
                    includePlanetReadback
                );
                const std::uint32_t eventsThisFrame = asyncEngine.lastRecordedReplayEventCount();
                const std::uint32_t physicsEventsThisFrame = asyncEngine.lastRecordedReplayPhysicsEventCount();
                if (eventsThisFrame > 0U) {
                    expectedPhysicsFrames += 1ULL;
                    totalEventsAdvanced += static_cast<std::uint64_t>(eventsThisFrame);
                }
                SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                double actualGpuWorkMilliseconds = 0.0;
                if (simulatePreRegistrationHostWait) {
                    // Simulate GPU finishing before trackSubmittedFence sees the fence (e.g., SDL3
                    // D3D12_Submit blocking inside IDXGISwapChain::Present before returning the fence).
                    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                    actualGpuWorkMilliseconds = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - gpuWorkStart
                    ).count();
                    std::this_thread::sleep_for(std::chrono::microseconds(16667));
                    asyncEngine.trackSubmittedFence(frameFence, includePlanetReadback, &asyncWorld);
                } else {
                    // Desktop order: hand fence to engine immediately WITHOUT waiting beforehand.
                    asyncEngine.trackSubmittedFence(frameFence, includePlanetReadback, &asyncWorld);
                    // Deterministically simulate GPU finishing between two loop iterations before the next poll.
                    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                    actualGpuWorkMilliseconds = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - gpuWorkStart
                    ).count();
                    if (simulatePostRegistrationVsyncWait) {
                        std::this_thread::sleep_for(std::chrono::microseconds(16667));
                    }
                }
                if (physicsEventsThisFrame > 0U && actualGpuWorkMilliseconds > 0.05) {
                    const double actualPerEventMilliseconds = std::clamp(
                        actualGpuWorkMilliseconds / static_cast<double>(physicsEventsThisFrame),
                        0.25,
                        25.0
                    );
                    recentActualGpuSamples[static_cast<std::size_t>(actualGpuSampleCount % 3ULL)] =
                        actualPerEventMilliseconds;
                    actualGpuSampleCount += 1ULL;
                    double filteredActualMilliseconds = actualPerEventMilliseconds;
                    if (actualGpuSampleCount >= 3ULL) {
                        std::array<double, 3> sortedActualSamples = recentActualGpuSamples;
                        std::sort(sortedActualSamples.begin(), sortedActualSamples.end());
                        filteredActualMilliseconds = sortedActualSamples[1];
                    }
                    actualGpuReferenceEstimateMilliseconds =
                        0.65 * actualGpuReferenceEstimateMilliseconds + 0.35 * filteredActualMilliseconds;
                }
            }
            asyncEngine.pollCompletedReadbacks(asyncWorld, true);

            const std::uint64_t recordedSamples = asyncEngine.completedReplayTimingSampleCount();
            const double finalEstimateMilliseconds = asyncEngine.smoothedReplayMillisecondsPerPhysicsEvent();
            const std::size_t leftoverTimingFences = asyncEngine.pendingReplayTimingSubmissionCount();
            asyncEngine.shutdown();

            const double estimateOverheadMilliseconds =
                finalEstimateMilliseconds - actualGpuReferenceEstimateMilliseconds;
            bool modePassed = false;
            if (simulatePreRegistrationHostWait) {
                // Already-signaled fences have an unknown completion instant and must never pollute
                // smoothedMillisecondsPerPhysicsEvent or count as measured physics timing samples.
                modePassed =
                    expectedPhysicsFrames >= 20ULL &&
                    recordedSamples == 0ULL &&
                    std::abs(finalEstimateMilliseconds - initialEstimateMilliseconds) < 1.0e-12 &&
                    leftoverTimingFences == 0U;
            } else {
                // Unsignaled fences tracked asynchronously must record all samples and track true
                // pre-sleep GPU work rather than absorbing the 16.667 ms post-completion VSync wait.
                modePassed =
                    expectedPhysicsFrames >= 20ULL &&
                    recordedSamples == expectedPhysicsFrames &&
                    std::abs(finalEstimateMilliseconds - initialEstimateMilliseconds) >= 1.0e-4 &&
                    leftoverTimingFences == 0U &&
                    (!simulatePostRegistrationVsyncWait || estimateOverheadMilliseconds <= 2.5);
            }
            if (!modePassed) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#130 async replay timing planetReadback=%d delayMode=%d): samples=%llu/%llu est=%.3f->%.3f ms actualGpuRef=%.3f ms overhead=%+.3f ms events=%llu pending=%zu\n",
                    includePlanetReadback ? 1 : 0,
                    delayModeIndex,
                    static_cast<unsigned long long>(recordedSamples),
                    static_cast<unsigned long long>(expectedPhysicsFrames),
                    initialEstimateMilliseconds,
                    finalEstimateMilliseconds,
                    actualGpuReferenceEstimateMilliseconds,
                    estimateOverheadMilliseconds,
                    static_cast<unsigned long long>(totalEventsAdvanced),
                    leftoverTimingFences
                );
                return false;
            }
            std::printf(
                "[test-gpu] #130 async replay timing (planetReadback=%d delayMode=%d): samples=%llu/%llu est=%.3f->%.3f ms actualGpuRef=%.3f ms overhead=%+.3f ms events=%llu\n",
                includePlanetReadback ? 1 : 0,
                delayModeIndex,
                static_cast<unsigned long long>(recordedSamples),
                static_cast<unsigned long long>(expectedPhysicsFrames),
                initialEstimateMilliseconds,
                finalEstimateMilliseconds,
                actualGpuReferenceEstimateMilliseconds,
                estimateOverheadMilliseconds,
                static_cast<unsigned long long>(totalEventsAdvanced)
            );
        }
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
