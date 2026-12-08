#include "player/support/SupportChecks.hpp"

#include "player/fixture/PlayerFootprintScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::support {

bool verifyPlayerFootprintSupport(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::engine;

    world::SimulationWorldState gpuWorld = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(gpuWorld, camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, gpuWorld)) {
        return false;
    }
    const auto ray = camera::computeCameraRayFromNormalizedScreen(
        gpuWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
    );
    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    simulationEngine.dispatchFrameSimulation(cmd, gpuWorld, 0.0, ray.origin, ray.directionUnit, false);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
    simulationEngine.trackSubmittedFence(fence, false);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    simulationEngine.pollCompletedReadbacks(gpuWorld, false);
    const auto probe = simulationEngine.latestProbeResult();

    if (!(player_contract::buoyancy::verifyLiquidFootprintSwimming(gpuWorld, simulationEngine, probe) &&
          player_contract::contact::verifyCliffAndTargetBinding(graphicsDevice, gpuWorld, simulationEngine) &&
          player_contract::probe::verifyFootprintReadbackCadence(graphicsDevice, gpuWorld, simulationEngine))) {
        return false;
    }
    simulationEngine.shutdown();

    const bool allFinite =
        std::isfinite(probe.playerFootSurfaceHeightMeters) &&
        std::isfinite(probe.footEastSurfaceHeightMeters) &&
        std::isfinite(probe.footWestSurfaceHeightMeters) &&
        std::isfinite(probe.footNorthSurfaceHeightMeters) &&
        std::isfinite(probe.footSouthSurfaceHeightMeters);
    const float maxFootSpread = std::max(
        std::max(std::abs(probe.footEastSurfaceHeightMeters - probe.playerFootSurfaceHeightMeters),
                 std::abs(probe.footWestSurfaceHeightMeters - probe.playerFootSurfaceHeightMeters)),
        std::max(std::abs(probe.footNorthSurfaceHeightMeters - probe.playerFootSurfaceHeightMeters),
                 std::abs(probe.footSouthSurfaceHeightMeters - probe.playerFootSurfaceHeightMeters))
    );
    if (!allFinite || maxFootSpread > 1.5f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 GPU 8-point foot probe): spread=%.3f\n", maxFootSpread);
        return false;
    }
    std::printf(
        "[test-gpu] #110 Player locomotion & GPU 8-pt capsule probe: jump/fall/cliff/fly/zoom/teleport=PASS | footH=%.2f m spread=%.3f m solid=%.2f\n",
        probe.playerFootSurfaceHeightMeters, maxFootSpread, probe.footSolidFraction
    );
    return true;
}

} // namespace derivean::application::test::player_contract::support
