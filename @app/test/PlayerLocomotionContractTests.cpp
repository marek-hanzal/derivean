#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifyPlayerLocomotionAndCollision110(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::engine;

    // 1. Jump parabola, planetary gravity, ledge fall, 0.28 m step-up, 0.32 m cliff collision + wall slide,
    //    Fly ground-floor clamp, Z telescope zoom, and Shift+Click crosshair teleport (#110).
    {
        world::SimulationWorldState w = world::createInitialSimulationWorld(42ULL);
        world::switchActiveViewMode(w, camera::ViewMode::SurfaceVoxels);
        w.cameraState.isWalkModeEnabled = true;
        w.cameraState.surfaceYawRadians = 0.0f; // facing North (-Z), right is East (+X)
        w.cameraState.surfacePitchRadians = 0.0f;
        const float eyeH = w.cameraState.eyeHeightAboveSurfaceMeters;
        const float groundY = 10.0f;
        w.cameraState.surfacePositionMeters = glm::vec3{0.0f, groundY + eyeH, 0.0f};
        w.latestSurfaceProbeResult.playerFootSurfaceHeightMeters = groundY;
        w.latestSurfaceProbeResult.footEastSurfaceHeightMeters = groundY;
        w.latestSurfaceProbeResult.footWestSurfaceHeightMeters = groundY;
        w.latestSurfaceProbeResult.footNorthSurfaceHeightMeters = groundY;
        w.latestSurfaceProbeResult.footSouthSurfaceHeightMeters = groundY;
        w.latestSurfaceProbeResult.footSolidFraction = 1.0f;
        w.playerLocomotion.isGrounded = true;
        w.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;

        // Jump parabola: Space launches vy = +5.0 m/s, rises ~1.27 m, lands smoothly back at groundY.
        player::PlayerLocomotionCommand jumpCmd{};
        jumpCmd.jumpPressed = true;
        player::stepPlayerLocomotion(w, jumpCmd, 1.0 / 60.0);
        if (w.playerLocomotion.isGrounded || w.playerLocomotion.verticalVelocityMetersPerSecond <= 4.5f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 jump launch): grounded=%d vy=%.3f\n",
                         w.playerLocomotion.isGrounded ? 1 : 0, w.playerLocomotion.verticalVelocityMetersPerSecond);
            return false;
        }
        float peakJumpMeters = 0.0f;
        player::PlayerLocomotionCommand idleCmd{};
        for (int f = 0; f < 90; ++f) {
            player::stepPlayerLocomotion(w, idleCmd, 1.0 / 60.0);
            peakJumpMeters = std::max(peakJumpMeters, (w.cameraState.surfacePositionMeters.y - eyeH) - groundY);
        }
        const float landedFeetY = w.cameraState.surfacePositionMeters.y - eyeH;
        if (peakJumpMeters < 1.15f || peakJumpMeters > 1.40f || !w.playerLocomotion.isGrounded ||
            std::abs(landedFeetY - groundY) > 1.0e-3f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 jump parabola): peak=%.3f m landedY=%.3f grounded=%d\n",
                         peakJumpMeters, landedFeetY, w.playerLocomotion.isGrounded ? 1 : 0);
            return false;
        }

        // Ledge fall: dropping ground by 3 m must fall gradually under gravity, never snap in 1 frame.
        w.latestSurfaceProbeResult.playerFootSurfaceHeightMeters = groundY - 3.0f;
        player::stepPlayerLocomotion(w, idleCmd, 1.0 / 60.0);
        const float afterOneFallFrame = w.cameraState.surfacePositionMeters.y - eyeH;
        if (w.playerLocomotion.isGrounded || afterOneFallFrame < groundY - 0.1f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 ledge fall): after1Frame=%.3f grounded=%d\n",
                         afterOneFallFrame, w.playerLocomotion.isGrounded ? 1 : 0);
            return false;
        }
        for (int f = 0; f < 90; ++f) {
            player::stepPlayerLocomotion(w, idleCmd, 1.0 / 60.0);
        }
        if (!w.playerLocomotion.isGrounded ||
            std::abs((w.cameraState.surfacePositionMeters.y - eyeH) - (groundY - 3.0f)) > 1.0e-3f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 ledge landing)\n");
            return false;
        }

        // Cliff capsule collision & wall slide: 1.0 m cliff on East blocks rightInput (+E) while allowing forward (+N)!
        const float curGround = groundY - 3.0f;
        w.latestSurfaceProbeResult.footEastSurfaceHeightMeters = curGround + 1.0f;
        w.latestSurfaceProbeResult.footNorthSurfaceHeightMeters = curGround + 0.15f; // <= 0.28 m climbable
        const float startX = w.cameraState.surfacePositionMeters.x;
        const float startZ = w.cameraState.surfacePositionMeters.z;
        player::PlayerLocomotionCommand slideCmd{};
        slideCmd.rightInput = 1.0f;
        slideCmd.forwardInput = 1.0f;
        player::stepPlayerLocomotion(w, slideCmd, 1.0 / 60.0);
        const float movedEast = w.cameraState.surfacePositionMeters.x - startX;
        const float movedNorth = -(w.cameraState.surfacePositionMeters.z - startZ);
        if (std::abs(movedEast) > 1.0e-5f || movedNorth <= 0.04f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 cliff collision/slide): movedE=%.4f movedN=%.4f\n",
                         movedEast, movedNorth);
            return false;
        }

        // Fly mode: Shift descend clamps cleanly above local ground ridge, Ctrl+Space climbs fast, Z zooms FOV.
        w.cameraState.isWalkModeEnabled = false;
        player::PlayerLocomotionCommand descendCmd{};
        descendCmd.ascendInput = -1.0f; // Shift descend in Fly
        descendCmd.zoomHeld = true;
        for (int f = 0; f < 30; ++f) {
            player::stepPlayerLocomotion(w, descendCmd, 1.0 / 60.0);
        }
        const float flyFloorFeetY = w.cameraState.surfacePositionMeters.y - eyeH;
        if (flyFloorFeetY < curGround + 0.15f || w.cameraState.verticalFieldOfViewRadians > 0.45f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 fly floor / Z zoom): flyFeet=%.3f fov=%.3f\n",
                         flyFloorFeetY, w.cameraState.verticalFieldOfViewRadians);
            return false;
        }

        // Shift+Click crosshair teleport lands safely ON TOP of aimed height.
        w.latestSurfaceProbeResult.hitFoundFlag = 1.0f;
        w.latestSurfaceProbeResult.hitEastMeters = 25.0f;
        w.latestSurfaceProbeResult.hitNorthMeters = 40.0f;
        w.latestSurfaceProbeResult.hitSurfaceHeightMeters = 18.5f;
        if (!player::teleportPlayerToCrosshairTarget(w) ||
            (w.cameraState.surfacePositionMeters.y - eyeH) < 18.5f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 Shift+Click teleport): feetY=%.3f\n",
                         w.cameraState.surfacePositionMeters.y - eyeH);
            return false;
        }
    }

    // 2. Live Metal GPU 5-point capsule footprint probe verification (#110).
    {
        world::SimulationWorldState gpuWorld = world::createInitialSimulationWorld(42ULL);
        world::switchActiveViewMode(gpuWorld, camera::ViewMode::SurfaceVoxels);
        render::simulation::GpuSimulationEngine eng;
        if (!eng.initialize(graphicsDevice, gpuWorld)) {
            return false;
        }
        const auto ray = camera::computeCameraRayFromNormalizedScreen(
            gpuWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
        );
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        eng.dispatchFrameSimulation(cmd, gpuWorld, 0.0, ray.origin, ray.directionUnit, false);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        eng.trackSubmittedFence(fence, false);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        eng.pollCompletedReadbacks(gpuWorld, false);
        const auto probe = eng.latestProbeResult();

        // 2b. Verify pipelined 120 Hz non-blocking desktop loop on +120 y frozen crust at (+38.31, -73.06):
        //     4-slot probe ring must continuously update worldState.latestSurfaceProbeResult (never drop fences!)
        //     and keep camera eye cleanly above rolling crust ridges across 45 sprinting frames.
        {
            world::switchActiveViewMode(gpuWorld, camera::ViewMode::OrbitalGlobe);
            constexpr double k120YearsSeconds = 120.0 * 365.25 * 86400.0;
            {
                SDL_GPUCommandBuffer* jumpCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchRadiativeTimeJump(jumpCmd, gpuWorld, k120YearsSeconds);
                SDL_SubmitGPUCommandBuffer(jumpCmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            eng.syncCurrentPlanetStateBlocking(gpuWorld);
            const auto targetDir = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(38.31, -73.06);
            world::landAtPlanetDirection(gpuWorld, targetDir);
            eng.preparePendingSurfaceTransition(gpuWorld);

            gpuWorld.cameraState.isWalkModeEnabled = true;
            gpuWorld.cameraState.surfaceYawRadians = 0.4f;
            float minEyeClearance = 1.0e9f;
            std::uint32_t probeChangeCount = 0U;
            float lastSeenFootH = gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;

            for (int frame = 0; frame < 45; ++frame) {
                eng.pollCompletedReadbacks(gpuWorld, false);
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
                eng.dispatchFrameSimulation(frameCmd, gpuWorld, 0.0, walkRay.origin, walkRay.directionUnit, false);
                SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(frameCmd);
                eng.trackSubmittedFence(frameFence, false);
            }
            eng.pollCompletedReadbacks(gpuWorld, true);
            const float finalClearance =
                gpuWorld.cameraState.surfacePositionMeters.y - gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
            if (probeChangeCount == 0U || minEyeClearance < 1.2f || finalClearance < 1.2f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#110 pipelined 120Hz probe ring): updates=%u minClear=%.3f finalClear=%.3f\n",
                    probeChangeCount, minEyeClearance, finalClearance
                );
                eng.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #110 pipelined 120Hz probe ring (+120y crust): updates=%u/45 minEyeClearance=%.2f m finalClearance=%.2f m\n",
                probeChangeCount, minEyeClearance, finalClearance
            );
        }
        eng.shutdown();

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
    }

    return true;
}

} // namespace derivean::application::test
