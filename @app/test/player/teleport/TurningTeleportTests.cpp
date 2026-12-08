#include "player/fixture/SolidPlayerFixture.hpp"

#include "device/service/GraphicsDevice.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::teleport {

bool verifyTurningTeleport(const SolidPlayerFixture& fixture) {
    using namespace derivean::engine;

    const auto& graphicsDevice = fixture.graphicsDevice;
    auto& gpuWorld = fixture.world;
    auto& simulationEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;

    // Follow-up Finding 2a exact repro: 1 km altitude, North probe completed, turn 4 deg East, Shift+Click
    // before new probe -> MUST reject stale North (0, 1000) and land at ~(+69.76, +997.64) via app loop ray!
    setFlatSolidDomainZero(fixture, [](float /*eastM*/, float /*northM*/) { return 0.0f; });
    gpuWorld.cameraState.isWalkModeEnabled = false;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 1000.0f, 0.0f};
    gpuWorld.cameraState.surfaceYawRadians = 0.0f;
    gpuWorld.cameraState.surfacePitchRadians = -0.25f * std::numbers::pi_v<float>; // -45 deg -> ~1000 m N
    dispatchBlockingSolidProbe(fixture);
    const float fourDegRad = 4.0f * (std::numbers::pi_v<float> / 180.0f);
    gpuWorld.cameraState.surfaceYawRadians = fourDegRad;
    const bool accepted4DegStale = player::teleportPlayerToCrosshairTarget(gpuWorld);
    if (accepted4DegStale || !gpuWorld.pendingCrosshairTeleport) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 follow-up Finding 2a 4-deg stale accepted): accepted=%d pending=%d\n",
            accepted4DegStale ? 1 : 0, gpuWorld.pendingCrosshairTeleport ? 1 : 0
        );
        simulationEngine.shutdown();
        return false;
    }
    const auto pre4DegAnchor = gpuWorld.surfaceAnchor;
    {
        const auto frameRay = player::resolveSurfaceProbeRayForFrame(gpuWorld, 16.0f / 10.0f);
        SDL_GPUCommandBuffer* c = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(c, gpuWorld, 0.0, frameRay.origin, frameRay.directionUnit, false);
        SDL_GPUFence* f = SDL_SubmitGPUCommandBufferAndAcquireFence(c);
        simulationEngine.trackSubmittedFence(f, false);
        simulationEngine.pollCompletedReadbacks(gpuWorld, true);
    }
    const auto anchorDelta4Deg = derivean::simulation::math::subtractVectors(
        gpuWorld.surfaceAnchor.anchorDirection, pre4DegAnchor.anchorDirection
    );
    const double R = gpuWorld.planetConfiguration.planetRadiusMeters;
    const float fourDegE = static_cast<float>(
        derivean::simulation::math::computeDotProduct(anchorDelta4Deg, pre4DegAnchor.eastAxis) * R
    ) + gpuWorld.cameraState.surfacePositionMeters.x;
    const float fourDegN = static_cast<float>(
        derivean::simulation::math::computeDotProduct(anchorDelta4Deg, pre4DegAnchor.northAxis) * R
    ) - gpuWorld.cameraState.surfacePositionMeters.z;
    const float landedBearingRad = std::atan2(fourDegE, fourDegN);
    const float landedHorizDist = std::hypot(fourDegE, fourDegN);
    if (std::abs(landedBearingRad - fourDegRad) > 0.003f || fourDegE < 65.0f ||
        landedHorizDist < 980.0f || landedHorizDist > 1030.0f ||
        gpuWorld.pendingCrosshairTeleport) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 follow-up Finding 2a 4-deg landing): got (%.2f, %.2f) bearing=%.3f deg (exp 4.000 deg)\n",
            fourDegE, fourDegN, landedBearingRad * (180.0f / std::numbers::pi_v<float>)
        );
        simulationEngine.shutdown();
        return false;
    }

    // Follow-up Finding 2b exact repro: on ground facing North -> turn East -> Shift+Click -> turn South
    // BEFORE dispatch -> normal app loop (resolveSurfaceProbeRayForFrame + dispatch + poll) MUST resolve
    // the clicked East target instead of hanging on South probes!
    setFlatSolidDomainZero(fixture, [](float /*eastM*/, float /*northM*/) { return 0.0f; });
    gpuWorld.cameraState.isWalkModeEnabled = true;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, eyeHeightMeters, 0.0f};
    gpuWorld.cameraState.surfaceYawRadians = 0.0f; // North
    gpuWorld.cameraState.surfacePitchRadians = -0.52f;
    dispatchBlockingSolidProbe(fixture);
    const auto pre2bAnchor = gpuWorld.surfaceAnchor;
    gpuWorld.cameraState.surfaceYawRadians = 0.5f * std::numbers::pi_v<float>; // East
    const bool immediateBeforeSouth = player::teleportPlayerToCrosshairTarget(gpuWorld);
    gpuWorld.cameraState.surfaceYawRadians = std::numbers::pi_v<float>; // Turn South BEFORE dispatch!
    if (immediateBeforeSouth || !gpuWorld.pendingCrosshairTeleport) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 follow-up Finding 2b arm pending East)\n");
        simulationEngine.shutdown();
        return false;
    }
    {
        const auto frameRay = player::resolveSurfaceProbeRayForFrame(gpuWorld, 16.0f / 10.0f);
        SDL_GPUCommandBuffer* c = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(c, gpuWorld, 0.0, frameRay.origin, frameRay.directionUnit, false);
        SDL_GPUFence* f = SDL_SubmitGPUCommandBufferAndAcquireFence(c);
        simulationEngine.trackSubmittedFence(f, false);
        simulationEngine.pollCompletedReadbacks(gpuWorld, true);
    }
    const auto anchorDelta2b = derivean::simulation::math::subtractVectors(
        gpuWorld.surfaceAnchor.anchorDirection, pre2bAnchor.anchorDirection
    );
    const float turnSouthLandedE = static_cast<float>(
        derivean::simulation::math::computeDotProduct(anchorDelta2b, pre2bAnchor.eastAxis) * R
    ) + gpuWorld.cameraState.surfacePositionMeters.x;
    const float turnSouthLandedN = static_cast<float>(
        derivean::simulation::math::computeDotProduct(anchorDelta2b, pre2bAnchor.northAxis) * R
    ) - gpuWorld.cameraState.surfacePositionMeters.z;
    if (gpuWorld.pendingCrosshairTeleport || turnSouthLandedE < 1.5f || std::abs(turnSouthLandedN) > 0.25f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 follow-up Finding 2b click-East-turn-South): pending=%d E=%.2f N=%.2f\n",
            gpuWorld.pendingCrosshairTeleport ? 1 : 0, turnSouthLandedE, turnSouthLandedN
        );
        simulationEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #110 follow-up Findings 1&2: 180m/sFly30mCliff=PASS | 2400m/sCoverage=PASS | 4deg1km=(%.2f,%.2f) | clickEastTurnSouth=(%.2f,%.2f)\n",
        fourDegE, fourDegN, turnSouthLandedE, turnSouthLandedN
    );
    return true;
}

} // namespace derivean::application::test::player_contract::teleport
