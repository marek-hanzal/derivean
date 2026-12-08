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

bool verifyStaleAnchorProbe(const SolidPlayerFixture& fixture) {
    using namespace derivean::engine;

    const auto& graphicsDevice = fixture.graphicsDevice;
    auto& gpuWorld = fixture.world;
    auto& simulationEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;

    // (g) Finding 3 (P1): Delayed pre-reanchor probe readback arriving AFTER a reanchor must NEVER overwrite
    //     the freshly translated collision patch in the new anchor frame.
    gpuWorld.pendingGpuShiftEastMeters = 0.0;
    gpuWorld.pendingGpuShiftNorthMeters = 0.0;
    std::vector<engine::gpu::GpuSurfaceCellState> wallStates;
    if (!simulationEngine.downloadActiveSurfaceStates(wallStates)) {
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
                auto& c = wallStates[base + static_cast<std::size_t>(n) * 512U + e];
                c.fluidDepthMeters = refD;
                c.bedrockElevationMeters = (eastM >= 5.0f) ? 30.0f : 0.0f;
                c.temperatureKelvin = 320.0f;
                c.solidFraction = 1.0f;
                c.thermalColumnDepthMeters = static_cast<float>(gpuWorld.planetConfiguration.referenceFluidDepthMeters);
            }
        }
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(wallStates)) {
        simulationEngine.shutdown();
        return false;
    }
    gpuWorld.cameraState.isWalkModeEnabled = false;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{3.95f, 16.0f + eyeHeightMeters, 0.0f};
    gpuWorld.cameraState.surfaceYawRadians = 0.0f;
    gpuWorld.cameraState.surfacePitchRadians = 0.0f;
    // First establish a valid probe at E=3.95 m.
    dispatchBlockingSolidProbe(fixture, glm::vec3{3.95f, 16.0f + eyeHeightMeters, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f});

    // Submit an in-flight probe in the OLD anchor generation (do NOT harvest yet!).
    {
        SDL_GPUCommandBuffer* oldProbeCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            oldProbeCmd, gpuWorld, 0.0, glm::vec3{3.95f, 16.0f + eyeHeightMeters, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* oldFence = SDL_SubmitGPUCommandBufferAndAcquireFence(oldProbeCmd);
        simulationEngine.trackSubmittedFence(oldFence, false);
    }

    // Step at 12 m/s across E=4.0 m -> triggers reanchor & translates patchCenterEast into new frame (~ -0.175 m).
    gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
    player::PlayerLocomotionCommand slowRight{};
    slowRight.rightInput = 1.0f;
    player::stepPlayerLocomotion(gpuWorld, slowRight, 1.0 / 60.0);
    const float translatedCenterE = gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters;

    // Now harvest the delayed OLD-generation probe readback: it MUST NOT overwrite translatedCenterE!
    simulationEngine.pollCompletedReadbacks(gpuWorld, true);
    if (std::abs(gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters - translatedCenterE) > 1.0e-4f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 P1 stale readback): patchCenterE=%.3f overwritten (expected %.3f)\n",
            gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters, translatedCenterE
        );
        simulationEngine.shutdown();
        return false;
    }

    // Subsequent 180 m/s Fly step MUST stop cleanly in front of the 30 m wall (now at local E = 1.0 m).
    gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 180.0f;
    player::PlayerLocomotionCommand fastRight{};
    fastRight.rightInput = 1.0f;
    player::stepPlayerLocomotion(gpuWorld, fastRight, 1.0 / 60.0);
    if (gpuWorld.cameraState.surfacePositionMeters.x >= 0.95f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 P1 post-stale-readback 180m/s fly): localE=%.3f m (wall at ~1.0 m)\n",
            gpuWorld.cameraState.surfacePositionMeters.x
        );
        simulationEngine.shutdown();
        return false;
    }
    return true;
}

} // namespace derivean::application::test::player_contract::probe
