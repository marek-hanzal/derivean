#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyAsyncPlanetReadbackSurvival(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    auto submitDesktopFrame = [&](bool requestPlanetSnapshot, bool pollAfterSubmit, bool waitAfterSubmit) {
        simulationEngine.preparePendingSurfaceTransition(worldState);
        const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 0.016);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            stepSeconds,
            glm::vec3{0.0f, 2.0f, 0.0f},
            glm::vec3{0.0f, -0.5f, -0.866f},
            requestPlanetSnapshot
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(fence, requestPlanetSnapshot);
        if (pollAfterSubmit) {
            simulationEngine.pollCompletedReadbacks(worldState, waitAfterSubmit);
        }
    };

    // Frame 0 control: establish a valid CPU planet snapshot at 0.016 s (step 1).
    submitDesktopFrame(true, true, true);
    if (std::abs(worldState.lastSyncedPlanetTimeSeconds - 0.016) > 1.0e-6 ||
        worldState.currentPlanetState.completedStepCount != 1ULL) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#75 control): lastSynced=%.4f s, step=%llu\n",
            worldState.lastSyncedPlanetTimeSeconds,
            static_cast<unsigned long long>(worldState.currentPlanetState.completedStepCount)
        );
        simulationEngine.shutdown();
        return false;
    }
    const double controlRadiatedEnergy = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;

    // Frames 1..29: normal probe-only frames with non-blocking polls.
    for (int frameIndex = 1; frameIndex < 30; ++frameIndex) {
        submitDesktopFrame(false, true, false);
    }

    // Frame 30 (0.496 s, step 31): request planet snapshot, DO NOT block; immediately submit Frame 31
    // (0.512 s, step 32) probe-only BEFORE polling Frame 30 so the planet fence is guaranteed in-flight.
    submitDesktopFrame(true, false, false);
    const double expectedSnapshotTimeSeconds = worldState.elapsedSimulationSeconds; // 0.496 s
    const std::uint64_t expectedSnapshotStepCount = worldState.completedSimulationSteps; // 31

    submitDesktopFrame(false, true, true);

    const bool timeMatchesCapturedFrame =
        std::abs(worldState.lastSyncedPlanetTimeSeconds - expectedSnapshotTimeSeconds) < 1.0e-6 &&
        std::abs(worldState.currentPlanetState.elapsedTimeSeconds - expectedSnapshotTimeSeconds) < 1.0e-6 &&
        worldState.currentPlanetState.completedStepCount == expectedSnapshotStepCount &&
        worldState.latestPlanetDiagnostics.completedStepCount == expectedSnapshotStepCount;
    const bool stateAdvancedPastControl =
        worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules >= controlRadiatedEnergy &&
        worldState.latestPlanetDiagnostics.maximumFlowSpeedMetersPerSecond > 0.0;

    simulationEngine.shutdown();
    if (!timeMatchesCapturedFrame || !stateAdvancedPastControl) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#75): syncedTime=%.4f (expected %.4f), step=%llu (expected %llu), flow=%.4e\n",
            worldState.lastSyncedPlanetTimeSeconds,
            expectedSnapshotTimeSeconds,
            static_cast<unsigned long long>(worldState.currentPlanetState.completedStepCount),
            static_cast<unsigned long long>(expectedSnapshotStepCount),
            worldState.latestPlanetDiagnostics.maximumFlowSpeedMetersPerSecond
        );
        return false;
    }

    // Regression 2 (#75 review): landing-triggered blocking planet sync between async submit and poll must
    // retire the earlier pending async snapshot and NEVER roll CPU metadata backward to step 31 over step 32 bytes.
    engine::world::SimulationWorldState landingWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(landingWorld, engine::camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine landingEngine;
    if (!landingEngine.initialize(graphicsDevice, landingWorld)) {
        return false;
    }
    auto submitLandingFrame = [&](bool requestPlanetSnapshot, bool pollAfterSubmit, bool waitAfterSubmit) {
        landingEngine.preparePendingSurfaceTransition(landingWorld);
        const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(landingWorld, 0.016);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        landingEngine.dispatchFrameSimulation(
            commandBuffer,
            landingWorld,
            stepSeconds,
            glm::vec3{0.0f, 2.0f, 0.0f},
            glm::vec3{0.0f, -0.5f, -0.866f},
            requestPlanetSnapshot
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        landingEngine.trackSubmittedFence(fence, requestPlanetSnapshot);
        if (pollAfterSubmit) {
            landingEngine.pollCompletedReadbacks(landingWorld, waitAfterSubmit);
        }
    };

    submitLandingFrame(true, true, true);
    for (int frameIndex = 1; frameIndex < 30; ++frameIndex) {
        submitLandingFrame(false, true, false);
    }
    // Submit async planet copy at step 31 (0.496 s), then probe-only step 32 (0.512 s).
    submitLandingFrame(true, false, false);
    submitLandingFrame(false, false, false);
    const double step32TimeSeconds = landingWorld.elapsedSimulationSeconds;
    const std::uint64_t step32Count = landingWorld.completedSimulationSteps;

    // Pause, request unvisited antipodal landing, run desktop non-blocking poll then blocking transition sync.
    landingWorld.isSimulationPaused = true;
    const auto antipodeDirection = derivean::simulation::math::scaleVector(landingWorld.surfaceAnchor.anchorDirection, -1.0);
    engine::world::switchActiveViewMode(landingWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(landingWorld, antipodeDirection);
    landingEngine.pollCompletedReadbacks(landingWorld, false);
    landingEngine.preparePendingSurfaceTransition(landingWorld);
    const std::vector<double> momentumAfterBlockingSync = landingWorld.currentPlanetState.momentumComponentX;

    // Now run blocking poll: CPU snapshot must remain at step 32 (0.512 s), never rolled back to step 31 (0.496 s).
    landingEngine.pollCompletedReadbacks(landingWorld, true);
    const bool stayedAtStep32 =
        std::abs(landingWorld.lastSyncedPlanetTimeSeconds - step32TimeSeconds) < 1.0e-6 &&
        std::abs(landingWorld.currentPlanetState.elapsedTimeSeconds - step32TimeSeconds) < 1.0e-6 &&
        landingWorld.currentPlanetState.completedStepCount == step32Count &&
        landingWorld.latestPlanetDiagnostics.completedStepCount == step32Count &&
        landingWorld.currentPlanetState.momentumComponentX == momentumAfterBlockingSync;
    landingEngine.shutdown();
    if (!stayedAtStep32) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#75 landing-between-submit-and-poll): syncedTime=%.4f (expected %.4f), step=%llu (expected %llu)\n",
            landingWorld.lastSyncedPlanetTimeSeconds,
            step32TimeSeconds,
            static_cast<unsigned long long>(landingWorld.currentPlanetState.completedStepCount),
            static_cast<unsigned long long>(step32Count)
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test
