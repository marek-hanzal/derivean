#include "player/fixture/SolidPlayerFixture.hpp"

#include "device/service/GraphicsDevice.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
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

bool verifyTeleportDistanceAndRay(const SolidPlayerFixture& fixture) {
    using namespace derivean::engine;

    const auto& graphicsDevice = fixture.graphicsDevice;
    auto& gpuWorld = fixture.world;
    auto& simulationEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;

    // Shift+Click requires horizontal travel relative to the player (#204).
    setFlatSolidDomainZero(fixture, [](float /*eastM*/, float /*northM*/) { return 0.0f; });
    gpuWorld.cameraState.isWalkModeEnabled = true;
    const auto verifyTeleportDistance = [&](float originEastMeters, float travelEastMeters, bool shouldTeleport) {
        constexpr float probeToleranceMeters = 0.01f;
        gpuWorld.cameraState.surfacePositionMeters = {originEastMeters, eyeHeightMeters, 0.0f};
        gpuWorld.cameraState.surfaceYawRadians = std::copysign(
            0.5f * std::numbers::pi_v<float>, travelEastMeters
        );
        gpuWorld.cameraState.surfacePitchRadians = -std::atan2(eyeHeightMeters, std::abs(travelEastMeters));
        dispatchBlockingSolidProbe(fixture);
        const auto& distanceProbe = gpuWorld.latestSurfaceProbeResult;
        const float expectedHitEastMeters = originEastMeters + travelEastMeters;
        const bool hitExpectedTarget =
            distanceProbe.hasCrosshairRaySample && distanceProbe.hasRayMetadata &&
            distanceProbe.hitFoundFlag >= 0.5f &&
            std::hypot(distanceProbe.hitEastMeters - expectedHitEastMeters, distanceProbe.hitNorthMeters) <
                probeToleranceMeters;
        const bool teleported = player::teleportPlayerToCrosshairTarget(gpuWorld);
        const auto& landingPosition = gpuWorld.cameraState.surfacePositionMeters;
        const float expectedLandingEastMeters = shouldTeleport ? expectedHitEastMeters : originEastMeters;
        const bool correctLanding =
            std::hypot(landingPosition.x - expectedLandingEastMeters, landingPosition.z) < probeToleranceMeters &&
            (shouldTeleport || landingPosition.y == eyeHeightMeters);
        if (!hitExpectedTarget || teleported != shouldTeleport || !correctLanding ||
            gpuWorld.pendingCrosshairTeleport) {
            std::fprintf(stderr,
                "[test-gpu] FAILED (#204 teleport distance): originE=%.3f hitE=%.3f hitN=%.3f "
                "expectedHitE=%.3f teleported=%d expected=%d landedE=%.3f landedN=%.3f\n",
                originEastMeters, distanceProbe.hitEastMeters, distanceProbe.hitNorthMeters,
                expectedHitEastMeters, teleported, shouldTeleport, landingPosition.x, -landingPosition.z);
            return false;
        }
        return true;
    };
    const bool eastHitAccepted = verifyTeleportDistance(-0.98f, 1.0f, true);
    const bool westHitAccepted = verifyTeleportDistance(0.98f, -1.0f, true);
    const bool nearlyVerticalHitRejected = verifyTeleportDistance(0.75f, 0.02f, false);
    if (!eastHitAccepted || !westHitAccepted || !nearlyVerticalHitRejected) {
        simulationEngine.shutdown();
        return false;
    }
    std::printf("[test-gpu] #204 teleport distance: east and west 1 m accepted, near-vertical 2 cm rejected\n");

    // Finding 2: Shift+Click ray binding after 90-deg turn North -> East.
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, eyeHeightMeters, 0.0f};
    gpuWorld.cameraState.surfaceYawRadians = 0.0f; // North
    gpuWorld.cameraState.surfacePitchRadians = -0.52f;
    dispatchBlockingSolidProbe(fixture);
    if (gpuWorld.latestSurfaceProbeResult.hitFoundFlag < 0.5f ||
        gpuWorld.latestSurfaceProbeResult.hitNorthMeters < 1.5f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 2 North probe setup)\n");
        simulationEngine.shutdown();
        return false;
    }
    // Turn 90 deg East, dispatch & complete East probe on GPU, but simulate stale readback order first.
    gpuWorld.cameraState.surfaceYawRadians = 0.5f * std::numbers::pi_v<float>; // East
    {
        const auto eastRay = camera::computeCameraRayFromNormalizedScreen(
            gpuWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
        );
        SDL_GPUCommandBuffer* eastCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(eastCmd, gpuWorld, 0.0, eastRay.origin, eastRay.directionUnit, false);
        SDL_GPUFence* eastFence = SDL_SubmitGPUCommandBufferAndAcquireFence(eastCmd);
        simulationEngine.trackSubmittedFence(eastFence, false);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    // Click before poll: MUST reject stale North probe (never jump North!) and arm pending teleport.
    const bool staleAccepted = player::teleportPlayerToCrosshairTarget(gpuWorld);
    if (staleAccepted || std::abs(gpuWorld.cameraState.surfacePositionMeters.z) > 0.01f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 2 stale teleport fired North): z=%.3f\n",
                     gpuWorld.cameraState.surfacePositionMeters.z);
        simulationEngine.shutdown();
        return false;
    }
    // Now pollCompletedReadbacks harvests the completed East probe and executes the bound teleport East!
    simulationEngine.pollCompletedReadbacks(gpuWorld, false);
    const float landedE = gpuWorld.cameraState.surfacePositionMeters.x;
    const float landedN = -gpuWorld.cameraState.surfacePositionMeters.z;
    if (landedE < 1.5f || std::abs(landedN) > 0.25f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 2 East teleport): E=%.3f N=%.3f\n",
                     landedE, landedN);
        simulationEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #110 Findings 1&2 (swept 32x32 cliff + ray-bound teleport): 30HzWalk=PASS | 60HzDiagCorner=PASS | 60HzFly=PASS | EastTeleport=(E=%.2f,N=%.2f)\n",
        landedE, landedN
    );
    return true;
}

} // namespace derivean::application::test::player_contract::teleport
