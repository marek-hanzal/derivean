#include "player/fixture/PlayerFootprintScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::probe {

// 2b. Verify pipelined 120 Hz non-blocking desktop loop on +120 y frozen crust at (+38.31, -73.06):
//     4-slot probe ring must continuously update worldState.latestSurfaceProbeResult (never drop fences!)
//     and keep camera eye cleanly above rolling crust ridges across 45 sprinting frames.
bool verifyFootprintReadbackCadence(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& gpuWorld,
    render::simulation::GpuSimulationEngine& simulationEngine
) {
    using namespace derivean::engine;

    world::switchActiveViewMode(gpuWorld, camera::ViewMode::OrbitalGlobe);
    constexpr double k120YearsSeconds = 120.0 * 365.25 * 86400.0;
    {
        SDL_GPUCommandBuffer* jumpCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchRadiativeTimeJump(jumpCmd, gpuWorld, k120YearsSeconds);
        SDL_SubmitGPUCommandBuffer(jumpCmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    simulationEngine.syncCurrentPlanetStateBlocking(gpuWorld);
    const auto targetDir = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(38.31, -73.06);
    world::landAtPlanetDirection(gpuWorld, targetDir);
    simulationEngine.preparePendingSurfaceTransition(gpuWorld);

    gpuWorld.cameraState.isWalkModeEnabled = true;
    gpuWorld.cameraState.surfaceYawRadians = 0.4f;
    float minEyeClearance = 1.0e9f;
    std::uint32_t probeChangeCount = 0U;
    float lastSeenFootH = gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;

    for (int frame = 0; frame < 45; ++frame) {
        simulationEngine.pollCompletedReadbacks(gpuWorld, false);
        if (std::abs(gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - lastSeenFootH) > 1.0e-4f) {
            ++probeChangeCount;
            lastSeenFootH = gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
        }
        player::PlayerLocomotionCommand walkCmd{};
        walkCmd.forwardInput = 1.0f;
        walkCmd.sprintHeld = true;
        player::stepPlayerLocomotion(gpuWorld, walkCmd, 1.0 / 120.0);

        const float clearance =
            gpuWorld.cameraState.surfacePositionMeters.y - gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
        minEyeClearance = std::min(minEyeClearance, clearance);

        const auto walkRay = camera::computeCameraRayFromNormalizedScreen(
            gpuWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
        );
        SDL_GPUCommandBuffer* frameCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(frameCmd, gpuWorld, 0.0, walkRay.origin, walkRay.directionUnit, false);
        SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(frameCmd);
        simulationEngine.trackSubmittedFence(frameFence, false);
    }
    simulationEngine.pollCompletedReadbacks(gpuWorld, true);
    const float finalClearance =
        gpuWorld.cameraState.surfacePositionMeters.y - gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
    if (probeChangeCount == 0U || minEyeClearance < 1.2f || finalClearance < 1.2f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 pipelined 120Hz probe ring): updates=%u minClear=%.3f finalClear=%.3f\n",
            probeChangeCount, minEyeClearance, finalClearance
        );
        simulationEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #110 pipelined 120Hz probe ring (+120y crust): updates=%u/45 minEyeClearance=%.2f m finalClearance=%.2f m\n",
        probeChangeCount, minEyeClearance, finalClearance
    );
    return true;
}

} // namespace derivean::application::test::player_contract::probe
