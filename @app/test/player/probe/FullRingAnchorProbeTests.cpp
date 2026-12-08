#include "player/fixture/SolidPlayerFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::probe {

bool verifyFullRingAnchorProbe(const SolidPlayerFixture& fixture) {
    using namespace derivean::engine;

    const auto& graphicsDevice = fixture.graphicsDevice;
    auto& gpuWorld = fixture.world;
    auto& simulationEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;

    // (h) Finding 4 (P1): Full 4-slot probe ring recycling in dispatchFrameSimulation must enforce the exact
    //     same anchorGeneration check as pollCompletedReadbacks — 4 unpolled old-anchor probes followed by a
    //     reanchor + new-anchor dispatch must NEVER overwrite the translated collision map center with E=3.95 m.
    gpuWorld.pendingGpuShiftEastMeters = 0.0;
    gpuWorld.pendingGpuShiftNorthMeters = 0.0;
    std::vector<engine::gpu::GpuSurfaceCellState> fullRingWallStates;
    if (!simulationEngine.downloadActiveSurfaceStates(fullRingWallStates)) {
        simulationEngine.shutdown();
        return false;
    }
    for (std::uint32_t d = 0U; d < 4U; ++d) {
        const float dx = engine::gpu::gpuSurfaceDomainSpacingMeters[d];
        const float halfSpan = 256.0f * dx;
        const float refD = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        const std::size_t base = static_cast<std::size_t>(d) * 512U * 512U;
        for (std::uint32_t n = 0U; n < 512U; ++n) {
            for (std::uint32_t e = 0U; e < 512U; ++e) {
                const float eastM = (static_cast<float>(e) + 0.5f) * dx - halfSpan;
                auto& c = fullRingWallStates[base + static_cast<std::size_t>(n) * 512U + e];
                c.fluidDepthMeters = refD;
                c.bedrockElevationMeters = (eastM >= 5.0f) ? 30.0f : 0.0f;
                c.temperatureKelvin = 320.0f;
                c.solidFraction = 1.0f;
                c.thermalColumnDepthMeters =
                    static_cast<float>(gpuWorld.planetConfiguration.referenceFluidDepthMeters);
            }
        }
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(fullRingWallStates)) {
        simulationEngine.shutdown();
        return false;
    }

    gpuWorld.cameraState.isWalkModeEnabled = false;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{3.95f, 16.0f + eyeHeightMeters, 0.0f};
    gpuWorld.cameraState.surfaceYawRadians = 0.0f;
    gpuWorld.cameraState.surfacePitchRadians = 0.0f;
    // Establish a valid initial probe at E=3.95 m in the old anchor.
    dispatchBlockingSolidProbe(fixture, glm::vec3{3.95f, 16.0f + eyeHeightMeters, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f});
    const std::uint64_t oldAnchorGen = gpuWorld.surfaceAnchorGeneration;

    // Fill all 4 probe ring slots with old-anchor dispatches WITHOUT calling pollCompletedReadbacks.
    for (std::uint32_t slotFill = 0U; slotFill < 4U; ++slotFill) {
        SDL_GPUCommandBuffer* oldProbeCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            oldProbeCmd, gpuWorld, 0.0, glm::vec3{3.95f, 16.0f + eyeHeightMeters, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* oldFence = SDL_SubmitGPUCommandBufferAndAcquireFence(oldProbeCmd);
        simulationEngine.trackSubmittedFence(oldFence, false);
    }

    // Move right at 12 m/s across the 4 m anchor boundary -> increments surfaceAnchorGeneration and
    // translates patchCenterEastMeters into the new anchor (~ -0.175 m).
    gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
    player::PlayerLocomotionCommand slowRight{};
    slowRight.rightInput = 1.0f;
    player::stepPlayerLocomotion(gpuWorld, slowRight, 1.0 / 60.0);
    const std::uint64_t newAnchorGen = gpuWorld.surfaceAnchorGeneration;
    const float translatedCenterE = gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters;
    const float translatedFootH = gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
    if (newAnchorGen != oldAnchorGen + 1ULL || translatedCenterE >= 0.0f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 P1 full-ring reanchor setup): gen=%llu->%llu translatedCenterE=%.3f\n",
            static_cast<unsigned long long>(oldAnchorGen),
            static_cast<unsigned long long>(newAnchorGen),
            translatedCenterE
        );
        simulationEngine.shutdown();
        return false;
    }

    // Dispatch a frame in the NEW anchor while all 4 probe ring slots are occupied by oldAnchorGen
    // (triggers full-ring recycling inside dispatchFrameSimulation).
    {
        const glm::vec3 newOrigin = gpuWorld.cameraState.surfacePositionMeters;
        SDL_GPUCommandBuffer* newProbeCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            newProbeCmd, gpuWorld, 0.0, newOrigin, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* newFence = SDL_SubmitGPUCommandBufferAndAcquireFence(newProbeCmd);
        simulationEngine.trackSubmittedFence(newFence, false);
    }

    // Recycling a stale old-generation slot MUST NOT publish it or revert patchCenterEastMeters to 3.95 m!
    if (std::abs(gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters - translatedCenterE) > 1.0e-4f ||
        std::abs(gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - translatedFootH) > 1.0e-4f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 P1 full-ring recycle published stale probe): patchCenterE=%.3f (expected %.3f) footH=%.3f (expected %.3f) probeGen=%llu activeGen=%llu\n",
            gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters,
            translatedCenterE,
            gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
            translatedFootH,
            static_cast<unsigned long long>(gpuWorld.latestSurfaceProbeResult.probeAnchorGeneration),
            static_cast<unsigned long long>(newAnchorGen)
        );
        simulationEngine.shutdown();
        return false;
    }

    // Now pollCompletedReadbacks must retire the remaining 3 old-anchor slots without publishing them
    // and cleanly publish the fresh new-anchor probe!
    simulationEngine.pollCompletedReadbacks(gpuWorld, true);
    const float newLocalE = gpuWorld.cameraState.surfacePositionMeters.x;
    if (gpuWorld.latestSurfaceProbeResult.probeAnchorGeneration != newAnchorGen ||
        simulationEngine.latestProbeResult().probeAnchorGeneration != newAnchorGen ||
        std::abs(gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters - newLocalE) > 0.25f ||
        std::abs(gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - translatedFootH) > 0.1f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 P1 full-ring post-poll new-gen publish): probeGen=%llu (exp %llu) patchCenterE=%.3f (near %.3f) footH=%.3f\n",
            static_cast<unsigned long long>(gpuWorld.latestSurfaceProbeResult.probeAnchorGeneration),
            static_cast<unsigned long long>(newAnchorGen),
            gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters,
            newLocalE,
            gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters
        );
        simulationEngine.shutdown();
        return false;
    }

    // Subsequent 180 m/s Fly step MUST stop cleanly in front of the 30 m wall (now at local E ~ 0.875 m).
    gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 180.0f;
    player::PlayerLocomotionCommand fastRight{};
    fastRight.rightInput = 1.0f;
    player::stepPlayerLocomotion(gpuWorld, fastRight, 1.0 / 60.0);
    if (gpuWorld.cameraState.surfacePositionMeters.x >= 0.95f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 P1 full-ring post-poll 180m/s fly): localE=%.3f m (wall at ~0.875 m)\n",
            gpuWorld.cameraState.surfacePositionMeters.x
        );
        simulationEngine.shutdown();
        return false;
    }
    return true;
}

} // namespace derivean::application::test::player_contract::probe
