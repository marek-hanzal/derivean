// Cohesive #110 locomotion, multi-scale swept D0/coarse capsule collision, strict ray-bound teleport, fluid buoyancy/swim, and 120 Hz probe ring tests (611 lines).
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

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

        // 2c. #110 review Finding 3: Live 4 m liquid ocean buoyancy & 3D swimming/diving (C dive, Space swim up, idle float).
        {
            if (probe.footSolidFraction > 0.05f || probe.footMobileFluidDepthMeters < 2.5f) {
                std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 3 liquid probe): solid=%.3f mobDepth=%.3f\n",
                             probe.footSolidFraction, probe.footMobileFluidDepthMeters);
                eng.shutdown();
                return false;
            }
            const float surfaceY = probe.playerFootSurfaceHeightMeters;
            const float eyeH = gpuWorld.cameraState.eyeHeightAboveSurfaceMeters;
            gpuWorld.cameraState.isWalkModeEnabled = true;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, surfaceY + eyeH, 0.0f};
            gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            gpuWorld.playerLocomotion.isGrounded = false;
            gpuWorld.latestSurfaceProbeResult = probe;

            player::PlayerLocomotionCommand diveCmd{};
            diveCmd.ascendInput = -1.0f; // C dive
            for (int f = 0; f < 60; ++f) {
                player::stepPlayerLocomotion(gpuWorld, diveCmd, 1.0 / 60.0);
            }
            const float afterDiveFeetY = gpuWorld.cameraState.surfacePositionMeters.y - eyeH;
            const float divedDepth = surfaceY - afterDiveFeetY;
            if (divedDepth < 1.5f || afterDiveFeetY < surfaceY - probe.footMobileFluidDepthMeters - 0.05f ||
                gpuWorld.playerLocomotion.isGrounded) {
                std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 3 C dive): dived=%.3f m feetY=%.3f surfY=%.3f grounded=%d\n",
                             divedDepth, afterDiveFeetY, surfaceY, gpuWorld.playerLocomotion.isGrounded ? 1 : 0);
                eng.shutdown();
                return false;
            }

            // Release all input while deeply submerged: Archimedes buoyancy must lift the player back upward.
            gpuWorld.cameraState.surfacePositionMeters.y = (surfaceY - 3.0f) + eyeH;
            gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            player::PlayerLocomotionCommand idleCmd{};
            for (int f = 0; f < 60; ++f) {
                player::stepPlayerLocomotion(gpuWorld, idleCmd, 1.0 / 60.0);
            }
            const float afterBuoyancyFeetY = gpuWorld.cameraState.surfacePositionMeters.y - eyeH;
            if (afterBuoyancyFeetY <= (surfaceY - 3.0f) + 0.5f) {
                std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 3 buoyancy float): feetY=%.3f (from %.3f)\n",
                             afterBuoyancyFeetY, surfaceY - 3.0f);
                eng.shutdown();
                return false;
            }

            // Swim up with Space (+1): must ascend cleanly back toward the surface.
            gpuWorld.cameraState.surfacePositionMeters.y = (surfaceY - 2.5f) + eyeH;
            gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            player::PlayerLocomotionCommand climbCmd{};
            climbCmd.ascendInput = 1.0f;
            for (int f = 0; f < 45; ++f) {
                player::stepPlayerLocomotion(gpuWorld, climbCmd, 1.0 / 60.0);
            }
            const float afterSwimUpFeetY = gpuWorld.cameraState.surfacePositionMeters.y - eyeH;
            if (afterSwimUpFeetY <= (surfaceY - 2.5f) + 1.2f) {
                std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 3 swim up): feetY=%.3f\n", afterSwimUpFeetY);
                eng.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #110 Finding 3 liquid buoyancy/swim: C-dive=%.2f m | idleFloat=+%.2f m | Space-swim=+%.2f m\n",
                divedDepth, afterBuoyancyFeetY - (surfaceY - 3.0f), afterSwimUpFeetY - (surfaceY - 2.5f)
            );
        }

        // 2d. #110 review Findings 1 & 2 on live Metal GPU solid D0:
        //     - Finding 1a: 30 Hz Walk D+Shift+Ctrl from E=-0.38 m into 4 m cliff at E>=0.
        //     - Finding 1b: 60 Hz Walk diagonal W+D+Shift+Ctrl from (-0.25,-0.25) into 4 m corner E>=0, N>=0.
        //     - Finding 1c: 60 Hz Fly D from E=-0.10 m, y=1.80 m into 4 m cliff at E>=0.
        //     - Finding 2:  Shift+Click ray/anchor binding after 90-deg turn North->East.
        {
            std::vector<gpu::GpuSurfaceCellState> solidStates;
            if (!eng.downloadActiveSurfaceStates(solidStates)) {
                eng.shutdown();
                return false;
            }
            const float planetRefDepthF = static_cast<float>(gpuWorld.planetConfiguration.referenceFluidDepthMeters);
            auto setFlatSolidD0 = [&](auto bedrockFn) {
                for (std::uint32_t n = 0U; n < 512U; ++n) {
                    const float northM = (static_cast<float>(n) + 0.5f - 256.0f) * 0.125f;
                    for (std::uint32_t e = 0U; e < 512U; ++e) {
                        const float eastM = (static_cast<float>(e) + 0.5f - 256.0f) * 0.125f;
                        auto& c = solidStates[static_cast<std::size_t>(n) * 512U + e];
                        c.fluidDepthMeters = 4.0f;
                        c.thermalColumnDepthMeters = planetRefDepthF;
                        c.solidFraction = 1.0f;
                        c.bedrockElevationMeters = bedrockFn(eastM, northM);
                        c.momentumEastMetersSquaredPerSecond = 0.0f;
                        c.momentumNorthMetersSquaredPerSecond = 0.0f;
                    }
                }
                eng.uploadSurfaceStatesBlocking(solidStates);
            };

            auto runSyncProbe = [&]() {
                const auto r = camera::computeCameraRayFromNormalizedScreen(
                    gpuWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
                );
                SDL_GPUCommandBuffer* c = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchFrameSimulation(c, gpuWorld, 0.0, r.origin, r.directionUnit, false);
                SDL_GPUFence* f = SDL_SubmitGPUCommandBufferAndAcquireFence(c);
                eng.trackSubmittedFence(f, false);
                eng.pollCompletedReadbacks(gpuWorld, true);
            };

            const float eyeH = gpuWorld.cameraState.eyeHeightAboveSurfaceMeters;

            // Finding 1a: 4 m solid cliff at E >= 0, 30 Hz Walk D+Shift+Ctrl from E = -0.38 m.
            setFlatSolidD0([](float eastM, float /*northM*/) { return (eastM >= 0.0f) ? 4.0f : 0.0f; });
            gpuWorld.cameraState.isWalkModeEnabled = true;
            gpuWorld.cameraState.surfaceYawRadians = 0.0f;
            gpuWorld.cameraState.surfacePitchRadians = 0.0f;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-0.38f, eyeH, 0.0f};
            gpuWorld.playerLocomotion.isGrounded = true;
            gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            runSyncProbe();
            {
                player::PlayerLocomotionCommand boostEast{};
                boostEast.rightInput = 1.0f;
                boostEast.sprintHeld = true;
                boostEast.boostHeld = true;
                player::stepPlayerLocomotion(gpuWorld, boostEast, 1.0 / 30.0);
                if (gpuWorld.cameraState.surfacePositionMeters.x >= -0.30f) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 1a 30Hz Walk boost cliff): camX=%.4f (must stay < -0.30)\n",
                                 gpuWorld.cameraState.surfacePositionMeters.x);
                    eng.shutdown();
                    return false;
                }
            }

            // Finding 1c: 60 Hz Fly D from E = -0.10 m, y = 1.80 m into 4 m cliff at E >= 0.
            gpuWorld.cameraState.isWalkModeEnabled = false;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-0.10f, 1.80f, 0.0f};
            runSyncProbe();
            {
                player::PlayerLocomotionCommand flyEast{};
                flyEast.rightInput = 1.0f;
                player::stepPlayerLocomotion(gpuWorld, flyEast, 1.0 / 60.0);
                if (gpuWorld.cameraState.surfacePositionMeters.x >= -0.09f) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 1c 60Hz Fly cliff): camX=%.4f (must stay <= -0.10)\n",
                                 gpuWorld.cameraState.surfacePositionMeters.x);
                    eng.shutdown();
                    return false;
                }
            }

            // Finding 1b: 4 m solid corner E >= 0 && N >= 0, 60 Hz Walk diagonal W+D+Shift+Ctrl from (-0.25, -0.25).
            setFlatSolidD0([](float eastM, float northM) { return (eastM >= 0.0f && northM >= 0.0f) ? 4.0f : 0.0f; });
            gpuWorld.cameraState.isWalkModeEnabled = true;
            gpuWorld.cameraState.surfaceYawRadians = 0.0f;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-0.25f, eyeH, 0.25f}; // E=-0.25, N=-0.25
            gpuWorld.playerLocomotion.isGrounded = true;
            gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            for (int f = 0; f < 2; ++f) {
                runSyncProbe();
                player::PlayerLocomotionCommand diagBoost{};
                diagBoost.forwardInput = 1.0f;
                diagBoost.rightInput = 1.0f;
                diagBoost.sprintHeld = true;
                diagBoost.boostHeld = true;
                player::stepPlayerLocomotion(gpuWorld, diagBoost, 1.0 / 60.0);
                const float curE = gpuWorld.cameraState.surfacePositionMeters.x;
                const float curN = -gpuWorld.cameraState.surfacePositionMeters.z;
                if (curE >= 0.0f && curN >= 0.0f) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 1b diagonal corner): E=%.4f N=%.4f inside cliff!\n",
                                 curE, curN);
                    eng.shutdown();
                    return false;
                }
            }

            // Finding 2: Shift+Click ray binding after 90-deg turn North -> East.
            setFlatSolidD0([](float /*eastM*/, float /*northM*/) { return 0.0f; });
            gpuWorld.cameraState.isWalkModeEnabled = true;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, eyeH, 0.0f};
            gpuWorld.cameraState.surfaceYawRadians = 0.0f; // North
            gpuWorld.cameraState.surfacePitchRadians = -0.52f;
            runSyncProbe();
            if (gpuWorld.latestSurfaceProbeResult.hitFoundFlag < 0.5f ||
                gpuWorld.latestSurfaceProbeResult.hitNorthMeters < 1.5f) {
                std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 2 North probe setup)\n");
                eng.shutdown();
                return false;
            }
            // Turn 90 deg East, dispatch & complete East probe on GPU, but simulate stale readback order first.
            gpuWorld.cameraState.surfaceYawRadians = 0.5f * std::numbers::pi_v<float>; // East
            {
                const auto eastRay = camera::computeCameraRayFromNormalizedScreen(
                    gpuWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
                );
                SDL_GPUCommandBuffer* eastCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchFrameSimulation(eastCmd, gpuWorld, 0.0, eastRay.origin, eastRay.directionUnit, false);
                SDL_GPUFence* eastFence = SDL_SubmitGPUCommandBufferAndAcquireFence(eastCmd);
                eng.trackSubmittedFence(eastFence, false);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            // Click before poll: MUST reject stale North probe (never jump North!) and arm pending teleport.
            const bool staleAccepted = player::teleportPlayerToCrosshairTarget(gpuWorld);
            if (staleAccepted || std::abs(gpuWorld.cameraState.surfacePositionMeters.z) > 0.01f) {
                std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 2 stale teleport fired North): z=%.3f\n",
                             gpuWorld.cameraState.surfacePositionMeters.z);
                eng.shutdown();
                return false;
            }
            // Now pollCompletedReadbacks harvests the completed East probe and executes the bound teleport East!
            eng.pollCompletedReadbacks(gpuWorld, false);
            const float landedE = gpuWorld.cameraState.surfacePositionMeters.x;
            const float landedN = -gpuWorld.cameraState.surfacePositionMeters.z;
            if (landedE < 1.5f || std::abs(landedN) > 0.25f) {
                std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 2 East teleport): E=%.3f N=%.3f\n",
                             landedE, landedN);
                eng.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #110 Findings 1&2 (swept 32x32 cliff + ray-bound teleport): 30HzWalk=PASS | 60HzDiagCorner=PASS | 60HzFly=PASS | EastTeleport=(E=%.2f,N=%.2f)\n",
                landedE, landedN
            );

            // Follow-up Finding 1a exact repro: D0 flat 0 m + 30 m solid cliff at E >= +1.5 m, Fly start
            // E = -1.0 m, feet = 16.0 m (eye = 17.62 m), wheel speed = 180 m/s, 1 frame D at 60 Hz (3.0 m step).
            setFlatSolidD0([](float eastM, float /*northM*/) { return (eastM >= 1.5f) ? 30.0f : 0.0f; });
            gpuWorld.cameraState.isWalkModeEnabled = false;
            gpuWorld.cameraState.surfaceYawRadians = 0.0f;
            gpuWorld.cameraState.surfacePitchRadians = 0.0f;
            gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 180.0f;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-1.0f, 16.0f + eyeH, 0.0f};
            runSyncProbe();
            {
                player::PlayerLocomotionCommand fastFlyEast{};
                fastFlyEast.rightInput = 1.0f;
                player::stepPlayerLocomotion(gpuWorld, fastFlyEast, 1.0 / 60.0);
                const float afterE = gpuWorld.cameraState.surfacePositionMeters.x;
                runSyncProbe();
                const float probeGroundAfter = gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
                if (afterE >= 1.5f || probeGroundAfter > 1.0f) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#110 follow-up Finding 1a 180m/s Fly 30m cliff): afterE=%.3f m (must < 1.5) probeGround=%.2f m\n",
                        afterE, probeGroundAfter
                    );
                    eng.shutdown();
                    return false;
                }
            }

            // Follow-up Finding 1b: 30 m cliff beyond coarse +/-16 m patch at E >= +20.0 m, 2400 m/s Fly (40 m/frame).
            // Unverified coverage past +/-16 m must block blind jump on frame 1, then stop cleanly before E = +20.0 m.
            setFlatSolidD0([](float eastM, float /*northM*/) { return (eastM >= 20.0f) ? 30.0f : 0.0f; });
            gpuWorld.cameraState.isWalkModeEnabled = false;
            gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 2400.0f;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-1.0f, 16.0f + eyeH, 0.0f};
            for (int step = 0; step < 3; ++step) {
                runSyncProbe();
                player::PlayerLocomotionCommand ultraFastEast{};
                ultraFastEast.rightInput = 1.0f;
                player::stepPlayerLocomotion(gpuWorld, ultraFastEast, 1.0 / 60.0);
                if (gpuWorld.cameraState.surfacePositionMeters.x >= 20.0f) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#110 follow-up Finding 1b unverified coverage cliff): step=%d E=%.3f >= 20.0\n",
                        step, gpuWorld.cameraState.surfacePositionMeters.x
                    );
                    eng.shutdown();
                    return false;
                }
            }
            gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;

            // Follow-up Finding 2a exact repro: 1 km altitude, North probe completed, turn 4 deg East, Shift+Click
            // before new probe -> MUST reject stale North (0, 1000) and land at ~(+69.76, +997.64) via app loop ray!
            setFlatSolidD0([](float /*eastM*/, float /*northM*/) { return 0.0f; });
            gpuWorld.cameraState.isWalkModeEnabled = false;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 1000.0f, 0.0f};
            gpuWorld.cameraState.surfaceYawRadians = 0.0f;
            gpuWorld.cameraState.surfacePitchRadians = -0.25f * std::numbers::pi_v<float>; // -45 deg -> ~1000 m N
            runSyncProbe();
            const float fourDegRad = 4.0f * (std::numbers::pi_v<float> / 180.0f);
            gpuWorld.cameraState.surfaceYawRadians = fourDegRad;
            const bool accepted4DegStale = player::teleportPlayerToCrosshairTarget(gpuWorld);
            if (accepted4DegStale || !gpuWorld.pendingCrosshairTeleport) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#110 follow-up Finding 2a 4-deg stale accepted): accepted=%d pending=%d\n",
                    accepted4DegStale ? 1 : 0, gpuWorld.pendingCrosshairTeleport ? 1 : 0
                );
                eng.shutdown();
                return false;
            }
            const auto pre4DegAnchor = gpuWorld.surfaceAnchor;
            {
                const auto frameRay = player::resolveSurfaceProbeRayForFrame(gpuWorld, 16.0f / 10.0f);
                SDL_GPUCommandBuffer* c = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchFrameSimulation(c, gpuWorld, 0.0, frameRay.origin, frameRay.directionUnit, false);
                SDL_GPUFence* f = SDL_SubmitGPUCommandBufferAndAcquireFence(c);
                eng.trackSubmittedFence(f, false);
                eng.pollCompletedReadbacks(gpuWorld, true);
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
                eng.shutdown();
                return false;
            }

            // Follow-up Finding 2b exact repro: on ground facing North -> turn East -> Shift+Click -> turn South
            // BEFORE dispatch -> normal app loop (resolveSurfaceProbeRayForFrame + dispatch + poll) MUST resolve
            // the clicked East target instead of hanging on South probes!
            setFlatSolidD0([](float /*eastM*/, float /*northM*/) { return 0.0f; });
            gpuWorld.cameraState.isWalkModeEnabled = true;
            gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, eyeH, 0.0f};
            gpuWorld.cameraState.surfaceYawRadians = 0.0f; // North
            gpuWorld.cameraState.surfacePitchRadians = -0.52f;
            runSyncProbe();
            const auto pre2bAnchor = gpuWorld.surfaceAnchor;
            gpuWorld.cameraState.surfaceYawRadians = 0.5f * std::numbers::pi_v<float>; // East
            const bool immediateBeforeSouth = player::teleportPlayerToCrosshairTarget(gpuWorld);
            gpuWorld.cameraState.surfaceYawRadians = std::numbers::pi_v<float>; // Turn South BEFORE dispatch!
            if (immediateBeforeSouth || !gpuWorld.pendingCrosshairTeleport) {
                std::fprintf(stderr, "[test-gpu] FAILED (#110 follow-up Finding 2b arm pending East)\n");
                eng.shutdown();
                return false;
            }
            {
                const auto frameRay = player::resolveSurfaceProbeRayForFrame(gpuWorld, 16.0f / 10.0f);
                SDL_GPUCommandBuffer* c = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchFrameSimulation(c, gpuWorld, 0.0, frameRay.origin, frameRay.directionUnit, false);
                SDL_GPUFence* f = SDL_SubmitGPUCommandBufferAndAcquireFence(c);
                eng.trackSubmittedFence(f, false);
                eng.pollCompletedReadbacks(gpuWorld, true);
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
                eng.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #110 follow-up Findings 1&2: 180m/sFly30mCliff=PASS | 2400m/sCoverage=PASS | 4deg1km=(%.2f,%.2f) | clickEastTurnSouth=(%.2f,%.2f)\n",
                fourDegE, fourDegN, turnSouthLandedE, turnSouthLandedN
            );
        }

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
