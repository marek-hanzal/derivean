// Player interaction fixtures share the production probe and locomotion path for swept collision,
// ray-bound teleport, buoyancy, and deferred probe readbacks (#110, #127, #172, #204, #221, #230) (2549 lines).
#include "FineCollisionPatchTests.hpp"
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test {

namespace {

bool verifyConservativeCrosshairProbe172(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::engine;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    std::vector<gpu::GpuSurfaceCellState> surfaceStates(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 0; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        gpu::GpuSurfaceCellState flatCell{};
        flatCell.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
        flatCell.temperatureKelvin = 300.0f;
        flatCell.depthTemperatureProduct = flatCell.fluidDepthMeters * flatCell.temperatureKelvin;
        flatCell.solidFraction = 1.0f;
        std::fill_n(surfaceStates.begin() + flatSurfaceIndex(domain, 0, 0), gpu::gpuSurfaceCellsPerDomain, flatCell);
    }
    // Isolated steps start at East 8.125 m, 34 m, and 264 m in the three fine domains.
    surfaceStates[flatSurfaceIndex(0, 321, 256)].bedrockElevationMeters = 2.0f;
    surfaceStates[flatSurfaceIndex(1, 290, 256)].bedrockElevationMeters = 10.0f;
    surfaceStates[flatSurfaceIndex(2, 289, 256)].bedrockElevationMeters = 40.0f;
    if (!gpuSimulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
        return false;
    }

    auto verifyRay = [&](const glm::vec3& origin, const glm::vec3& direction, int expectedDomain, float expectedEast) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#172 probe command): %s\n", SDL_GetError());
            return false;
        }
        gpuSimulationEngine.dispatchFrameSimulation(commandBuffer, worldState, 0.0, origin, direction, false);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#172 probe submission): %s\n", SDL_GetError());
            return false;
        }
        gpuSimulationEngine.trackSubmittedFence(fence, false);
        gpuSimulationEngine.pollCompletedReadbacks(worldState, true);
        const auto& probe = gpuSimulationEngine.latestProbeResult();
        const bool passed = expectedDomain < 0
            ? probe.hitFoundFlag < 0.5f
            : probe.hitFoundFlag >= 0.5f && probe.hitDomainIndex == static_cast<float>(expectedDomain) &&
                std::abs(probe.hitEastMeters - expectedEast) < 0.0005f;
        if (!passed) {
            std::fprintf(stderr, "[test-gpu] FAILED (#172 crosshair): origin=(%.6f,%.3f,%.6f) "
                "expected domain=%d east=%.6f, hit=%.0f domain=%.0f east=%.6f\n",
                origin.x, origin.y, origin.z, expectedDomain, expectedEast,
                probe.hitFoundFlag, probe.hitDomainIndex, probe.hitEastMeters);
        }
        return passed;
    };

    int wallHits = 0;
    for (int originIndex = 0; originIndex < 12; ++originIndex) {
        wallHits += verifyRay({-0.01f * static_cast<float>(originIndex), 1.0f, -0.0625f}, {1, 0, 0}, 0, 8.125f);
    }
    const bool westwardFace = verifyRay({12, 1, -0.0625f}, {-1, 0, 0}, 0, 8.25f);
    const bool shortCorner = verifyRay({0, 1, 8.0005f}, glm::normalize(glm::vec3{1, 0, -1}), 0, 8.125f);
    const bool domainOneEntry = verifyRay({30, 1, -0.5f}, {1, 0, 0}, 1, 34.0f);
    const bool domainTwoEntry = verifyRay({252, 1, -0.5f}, {1, 0, 0}, 2, 264.0f);
    const glm::vec3 diagonal = glm::normalize(glm::vec3{1, 0, -1});
    const bool domainOneCorner = verifyRay({30, 1, 3.0005f}, diagonal, 1, 34.0f);
    const bool domainTwoCorner = verifyRay({252, 1, 4.0005f}, diagonal, 2, 264.0f);
    // Clearance crosses zero just inside D1. Leave a sub-millimeter margin for backend rounding.
    const bool closingFace = verifyRay(
        {1.031567931f, 989.09912109375f, 0}, {0.249616832f, -0.968344688f, 0}, 1, 256.0f
    );
    const float outerEastEdge = 256.0f * gpu::gpuSurfaceDomainSpacingMeters[3];
    const bool outerEastWall = verifyRay({outerEastEdge, 8000, 0}, {0, -1, 0}, 3, outerEastEdge);
    const bool outerWestWall = verifyRay({-outerEastEdge, 8000, 0}, {0, -1, 0}, 3, -outerEastEdge);
    const bool sky = verifyRay({0, 1, 0}, glm::normalize(glm::vec3{0.25f, 0.5f, -1}), -1, 0);
    const bool horizontalSky = verifyRay({0, 8000, 0}, diagonal, -1, 0);
    std::printf("[test-gpu] #172 wall hits=%d/12 west=%d corners(D0/D1/D2)=%d/%d/%d D1=%d D2=%d exit=%d outer=%d/%d sky=%d/%d\n",
        wallHits, westwardFace, shortCorner, domainOneCorner, domainTwoCorner, domainOneEntry, domainTwoEntry,
        closingFace, outerEastWall, outerWestWall, sky, horizontalSky);
    return wallHits == 12 && westwardFace && shortCorner && domainOneEntry && domainTwoEntry &&
        domainOneCorner && domainTwoCorner && closingFace && outerEastWall && outerWestWall && sky && horizontalSky;
}

} // namespace

bool verifyPlayerLocomotionAndCollision110(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifySwimmingSupport323(graphicsDevice)) {
        return false;
    }
    using namespace derivean::engine;

    if (!verifySurfaceProbeColumnMeasurements(graphicsDevice) ||
        !verifyPlayerSupportBySurfaceMaterial(graphicsDevice) ||
        !verifyConservativeCrosshairProbe172(graphicsDevice)) {
        return false;
    }
    if (!verifyHudPreservesReanchoredCollisionProbe(graphicsDevice)) {
        return false;
    }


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

            // Shift+Click requires horizontal travel relative to the player (#204).
            setFlatSolidD0([](float /*eastM*/, float /*northM*/) { return 0.0f; });
            gpuWorld.cameraState.isWalkModeEnabled = true;
            const auto verifyTeleportDistance = [&](float originEastMeters, float travelEastMeters, bool shouldTeleport) {
                constexpr float probeToleranceMeters = 0.01f;
                gpuWorld.cameraState.surfacePositionMeters = {originEastMeters, eyeH, 0.0f};
                gpuWorld.cameraState.surfaceYawRadians = std::copysign(
                    0.5f * std::numbers::pi_v<float>, travelEastMeters
                );
                gpuWorld.cameraState.surfacePitchRadians = -std::atan2(eyeH, std::abs(travelEastMeters));
                runSyncProbe();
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
                    (shouldTeleport || landingPosition.y == eyeH);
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
                eng.shutdown();
                return false;
            }
            std::printf("[test-gpu] #204 teleport distance: east and west 1 m accepted, near-vertical 2 cm rejected\n");

            // Finding 2: Shift+Click ray binding after 90-deg turn North -> East.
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

            auto dispatchAndHarvestProbe = [&](const glm::vec3& origin, const glm::vec3& dir) {
                SDL_GPUCommandBuffer* c = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchFrameSimulation(c, gpuWorld, 0.0, origin, dir, false);
                SDL_GPUFence* f = SDL_SubmitGPUCommandBufferAndAcquireFence(c);
                eng.trackSubmittedFence(f, false);
                eng.pollCompletedReadbacks(gpuWorld, true);
            };

            // (e) Finding 1 (P1): 1-voxel-wide (0.125 m, column 274: E in [2.25, 2.375) m) 30 m solid cliff in D0.
            //     141 m/s and 180 m/s Fly steps MUST be blocked cleanly before the thin cliff (never slip through coarse map).
            {
                gpuWorld.pendingGpuShiftEastMeters = 0.0;
                gpuWorld.pendingGpuShiftNorthMeters = 0.0;
                std::vector<engine::gpu::GpuSurfaceCellState> thinCliffStates;
                if (!eng.downloadActiveSurfaceStates(thinCliffStates)) {
                    eng.shutdown();
                    return false;
                }
                for (std::uint32_t d = 0U; d < 4U; ++d) {
                    const float refD = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
                    const std::size_t base = static_cast<std::size_t>(d) * 512U * 512U;
                    for (std::uint32_t n = 0U; n < 512U; ++n) {
                        for (std::uint32_t e = 0U; e < 512U; ++e) {
                            auto& c = thinCliffStates[base + static_cast<std::size_t>(n) * 512U + e];
                            const bool isThinWall = (d == 0U && e == 274U);
                            c.fluidDepthMeters = refD;
                            c.bedrockElevationMeters = isThinWall ? 30.0f : 0.0f;
                            c.temperatureKelvin = 320.0f;
                            c.solidFraction = 1.0f;
                            c.thermalColumnDepthMeters = static_cast<float>(gpuWorld.planetConfiguration.referenceFluidDepthMeters);
                        }
                    }
                }
                if (!eng.uploadSurfaceStatesBlocking(thinCliffStates)) {
                    eng.shutdown();
                    return false;
                }
                gpuWorld.cameraState.isWalkModeEnabled = false;
                gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 16.0f + eyeH, 0.0f};
                gpuWorld.cameraState.surfaceYawRadians = 0.0f;
                gpuWorld.cameraState.surfacePitchRadians = 0.0f;
                dispatchAndHarvestProbe(glm::vec3{0.0f, 16.0f + eyeH, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f});

                for (const float testSpeed : {141.0f, 180.0f}) {
                    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 16.0f + eyeH, 0.0f};
                    gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = testSpeed;
                    player::PlayerLocomotionCommand flyRight{};
                    flyRight.rightInput = 1.0f;
                    player::stepPlayerLocomotion(gpuWorld, flyRight, 1.0 / 60.0);
                    const float endEast = gpuWorld.cameraState.surfacePositionMeters.x;
                    if (endEast >= 2.24f) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#110 P1 1-voxel D0 cliff at %.0f m/s): endEast=%.3f m (expected < 2.24 m) | patchValid=%.1f patchCenter=(%.2f,%.2f) coarse[16..20]=(%.1f,%.1f,%.1f,%.1f,%.1f) fine[28..31]=(%.1f,%.1f,%.1f,%.1f)\n",
                            testSpeed, endEast,
                            gpuWorld.latestSurfaceProbeResult.patchValidFlag,
                            gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters,
                            gpuWorld.latestSurfaceProbeResult.patchCenterNorthMeters,
                            gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 16U],
                            gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 17U],
                            gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 18U],
                            gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 19U],
                            gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 20U],
                            gpuWorld.latestSurfaceProbeResult.localSolidHeightPatch[16U * 32U + 28U],
                            gpuWorld.latestSurfaceProbeResult.localSolidHeightPatch[16U * 32U + 29U],
                            gpuWorld.latestSurfaceProbeResult.localSolidHeightPatch[16U * 32U + 30U],
                            gpuWorld.latestSurfaceProbeResult.localSolidHeightPatch[16U * 32U + 31U]
                        );
                        eng.shutdown();
                        return false;
                    }
                }
            }

            // (f) Finding 2 (P2): Shift+Click at E=3.95 m + holding W across the 4 m reanchor threshold in the same frame
            //     must preserve and reproject pendingCrosshairTeleport instead of dropping the click.
            {
                std::vector<engine::gpu::GpuSurfaceCellState> flatStates;
                if (!eng.downloadActiveSurfaceStates(flatStates)) {
                    eng.shutdown();
                    return false;
                }
                for (std::uint32_t d = 0U; d < 4U; ++d) {
                    const float refD = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
                    const std::size_t base = static_cast<std::size_t>(d) * 512U * 512U;
                    for (std::size_t i = 0U; i < 512U * 512U; ++i) {
                        auto& c = flatStates[base + i];
                        c.fluidDepthMeters = refD;
                        c.bedrockElevationMeters = 0.0f;
                        c.temperatureKelvin = 320.0f;
                        c.solidFraction = 1.0f;
                        c.thermalColumnDepthMeters = static_cast<float>(gpuWorld.planetConfiguration.referenceFluidDepthMeters);
                    }
                }
                if (!eng.uploadSurfaceStatesBlocking(flatStates)) {
                    eng.shutdown();
                    return false;
                }
                gpuWorld.cameraState.isWalkModeEnabled = true;
                gpuWorld.cameraState.surfacePositionMeters = glm::vec3{3.95f, eyeH, 0.0f};
                gpuWorld.cameraState.surfaceYawRadians = 0.0f;
                gpuWorld.cameraState.surfacePitchRadians = -0.15f;
                dispatchAndHarvestProbe(glm::vec3{3.95f, eyeH, 0.0f}, camera::computeSurfaceForwardDirection(gpuWorld.cameraState));

                // Turn East, Shift+Click (queues pending teleport), then walk East in the same frame across E=4.0 m.
                gpuWorld.cameraState.surfaceYawRadians = 1.5707963f; // East (+X)
                gpuWorld.cameraState.surfacePitchRadians = -0.10f;
                const auto preClickAnchor = gpuWorld.surfaceAnchor;
                const bool immediate = player::teleportPlayerToCrosshairTarget(gpuWorld);
                if (immediate || !gpuWorld.pendingCrosshairTeleport) {
                    std::fprintf(stderr, "[test-gpu] FAILED (#110 P2 click+reanchor): expected pendingCrosshairTeleport=true\n");
                    eng.shutdown();
                    return false;
                }
                const std::uint64_t genBeforeStep = gpuWorld.surfaceAnchorGeneration;
                player::PlayerLocomotionCommand walkCmd{};
                walkCmd.forwardInput = 1.0f;
                walkCmd.sprintHeld = true;
                player::stepPlayerLocomotion(gpuWorld, walkCmd, 1.0 / 60.0);
                if (gpuWorld.surfaceAnchorGeneration == genBeforeStep || !gpuWorld.pendingCrosshairTeleport) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#110 P2 click+reanchor): gen=%llu->%llu pending=%d\n",
                        static_cast<unsigned long long>(genBeforeStep),
                        static_cast<unsigned long long>(gpuWorld.surfaceAnchorGeneration),
                        gpuWorld.pendingCrosshairTeleport ? 1 : 0
                    );
                    eng.shutdown();
                    return false;
                }
                const auto resolvedRay = player::resolveSurfaceProbeRayForFrame(gpuWorld, 16.0f / 10.0f);
                dispatchAndHarvestProbe(resolvedRay.origin, resolvedRay.directionUnit);
                // Player should have teleported ~16 m East of preClickAnchor (well beyond the 4.08 m single step).
                const auto postDelta = simulation::math::subtractVectors(
                    gpuWorld.surfaceAnchor.anchorDirection, preClickAnchor.anchorDirection
                );
                const double movedEast =
                    simulation::math::computeDotProduct(postDelta, preClickAnchor.eastAxis) *
                        gpuWorld.planetConfiguration.planetRadiusMeters +
                    gpuWorld.cameraState.surfacePositionMeters.x;
                if (movedEast < 12.0 || gpuWorld.pendingCrosshairTeleport) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#110 P2 click+reanchor teleport): movedEast=%.2f m pending=%d\n",
                        movedEast, gpuWorld.pendingCrosshairTeleport ? 1 : 0
                    );
                    eng.shutdown();
                    return false;
                }
            }

            // (g) Finding 3 (P1): Delayed pre-reanchor probe readback arriving AFTER a reanchor must NEVER overwrite
            //     the freshly translated collision patch in the new anchor frame.
            {
                gpuWorld.pendingGpuShiftEastMeters = 0.0;
                gpuWorld.pendingGpuShiftNorthMeters = 0.0;
                std::vector<engine::gpu::GpuSurfaceCellState> wallStates;
                if (!eng.downloadActiveSurfaceStates(wallStates)) {
                    eng.shutdown();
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
                if (!eng.uploadSurfaceStatesBlocking(wallStates)) {
                    eng.shutdown();
                    return false;
                }
                gpuWorld.cameraState.isWalkModeEnabled = false;
                gpuWorld.cameraState.surfacePositionMeters = glm::vec3{3.95f, 16.0f + eyeH, 0.0f};
                gpuWorld.cameraState.surfaceYawRadians = 0.0f;
                gpuWorld.cameraState.surfacePitchRadians = 0.0f;
                // First establish a valid probe at E=3.95 m.
                dispatchAndHarvestProbe(glm::vec3{3.95f, 16.0f + eyeH, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f});

                // Submit an in-flight probe in the OLD anchor generation (do NOT harvest yet!).
                {
                    SDL_GPUCommandBuffer* oldProbeCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    eng.dispatchFrameSimulation(
                        oldProbeCmd, gpuWorld, 0.0, glm::vec3{3.95f, 16.0f + eyeH, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                    );
                    SDL_GPUFence* oldFence = SDL_SubmitGPUCommandBufferAndAcquireFence(oldProbeCmd);
                    eng.trackSubmittedFence(oldFence, false);
                }

                // Step at 12 m/s across E=4.0 m -> triggers reanchor & translates patchCenterEast into new frame (~ -0.175 m).
                gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
                player::PlayerLocomotionCommand slowRight{};
                slowRight.rightInput = 1.0f;
                player::stepPlayerLocomotion(gpuWorld, slowRight, 1.0 / 60.0);
                const float translatedCenterE = gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters;

                // Now harvest the delayed OLD-generation probe readback: it MUST NOT overwrite translatedCenterE!
                eng.pollCompletedReadbacks(gpuWorld, true);
                if (std::abs(gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters - translatedCenterE) > 1.0e-4f) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#110 P1 stale readback): patchCenterE=%.3f overwritten (expected %.3f)\n",
                        gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters, translatedCenterE
                    );
                    eng.shutdown();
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
                    eng.shutdown();
                    return false;
                }
            }

            // (h) Finding 4 (P1): Full 4-slot probe ring recycling in dispatchFrameSimulation must enforce the exact
            //     same anchorGeneration check as pollCompletedReadbacks — 4 unpolled old-anchor probes followed by a
            //     reanchor + new-anchor dispatch must NEVER overwrite the translated collision map center with E=3.95 m.
            {
                gpuWorld.pendingGpuShiftEastMeters = 0.0;
                gpuWorld.pendingGpuShiftNorthMeters = 0.0;
                std::vector<engine::gpu::GpuSurfaceCellState> fullRingWallStates;
                if (!eng.downloadActiveSurfaceStates(fullRingWallStates)) {
                    eng.shutdown();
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
                if (!eng.uploadSurfaceStatesBlocking(fullRingWallStates)) {
                    eng.shutdown();
                    return false;
                }

                gpuWorld.cameraState.isWalkModeEnabled = false;
                gpuWorld.cameraState.surfacePositionMeters = glm::vec3{3.95f, 16.0f + eyeH, 0.0f};
                gpuWorld.cameraState.surfaceYawRadians = 0.0f;
                gpuWorld.cameraState.surfacePitchRadians = 0.0f;
                // Establish a valid initial probe at E=3.95 m in the old anchor.
                dispatchAndHarvestProbe(glm::vec3{3.95f, 16.0f + eyeH, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f});
                const std::uint64_t oldAnchorGen = gpuWorld.surfaceAnchorGeneration;

                // Fill all 4 probe ring slots with old-anchor dispatches WITHOUT calling pollCompletedReadbacks.
                for (std::uint32_t slotFill = 0U; slotFill < 4U; ++slotFill) {
                    SDL_GPUCommandBuffer* oldProbeCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    eng.dispatchFrameSimulation(
                        oldProbeCmd, gpuWorld, 0.0, glm::vec3{3.95f, 16.0f + eyeH, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                    );
                    SDL_GPUFence* oldFence = SDL_SubmitGPUCommandBufferAndAcquireFence(oldProbeCmd);
                    eng.trackSubmittedFence(oldFence, false);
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
                    eng.shutdown();
                    return false;
                }

                // Dispatch a frame in the NEW anchor while all 4 probe ring slots are occupied by oldAnchorGen
                // (triggers full-ring recycling inside dispatchFrameSimulation).
                {
                    const glm::vec3 newOrigin = gpuWorld.cameraState.surfacePositionMeters;
                    SDL_GPUCommandBuffer* newProbeCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    eng.dispatchFrameSimulation(
                        newProbeCmd, gpuWorld, 0.0, newOrigin, glm::vec3{0.0f, -1.0f, 0.0f}, false
                    );
                    SDL_GPUFence* newFence = SDL_SubmitGPUCommandBufferAndAcquireFence(newProbeCmd);
                    eng.trackSubmittedFence(newFence, false);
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
                    eng.shutdown();
                    return false;
                }

                // Now pollCompletedReadbacks must retire the remaining 3 old-anchor slots without publishing them
                // and cleanly publish the fresh new-anchor probe!
                eng.pollCompletedReadbacks(gpuWorld, true);
                const float newLocalE = gpuWorld.cameraState.surfacePositionMeters.x;
                if (gpuWorld.latestSurfaceProbeResult.probeAnchorGeneration != newAnchorGen ||
                    eng.latestProbeResult().probeAnchorGeneration != newAnchorGen ||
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
                    eng.shutdown();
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
                    eng.shutdown();
                    return false;
                }
            }
            std::printf(
                "[test-gpu] #110 review follow-up (1-voxel cliff / click+reanchor / stale-gen readback / full-ring recycle): PASS\n"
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

    // 3. Issue #127 live Metal GPU wave collision, density-coupled Archimedes buoyancy,
    //    dynamic solid uplift, and sub-surface underside rendering safety.
    {
        world::SimulationWorldState waveWorld = world::createInitialSimulationWorld(42ULL);
        world::switchActiveViewMode(waveWorld, camera::ViewMode::SurfaceVoxels);
        render::simulation::GpuSimulationEngine waveEngine;
        if (!waveEngine.initialize(graphicsDevice, waveWorld)) {
            return false;
        }

        const float eyeHeightMeters = waveWorld.cameraState.eyeHeightAboveSurfaceMeters;
        const float planetReferenceDepthMeters =
            static_cast<float>(waveWorld.planetConfiguration.referenceFluidDepthMeters);
        const float magmaMaterialSlot = static_cast<float>(
            derivean::simulation::material::computeGpuMaterialTableIndex(
                derivean::simulation::material::makeMoltenMaterial(
                    derivean::simulation::material::MaterialIdentifier::Peridotite
                )
            )
        );
        const float waterMaterialSlot = static_cast<float>(
            derivean::simulation::material::computeGpuMaterialTableIndex(
                derivean::simulation::material::MaterialIdentifier::Water
            )
        );

        auto dispatchBlockingProbe = [&](double simulationDeltaSeconds) {
            const auto cameraRay = camera::computeCameraRayFromNormalizedScreen(
                waveWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
            );
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            waveEngine.dispatchFrameSimulation(
                commandBuffer, waveWorld, simulationDeltaSeconds, cameraRay.origin, cameraRay.directionUnit, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            waveEngine.trackSubmittedFence(fence, false);
            waveEngine.pollCompletedReadbacks(waveWorld, true);
        };

        // 3a. 20 s live Metal GPU active molten wave idle + walking (600 frames @ 30 Hz = 20.0 s)
        //     with pipelined non-blocking probe readback: camera eye must NEVER clip beneath local wave surface.
        {
            std::vector<gpu::GpuSurfaceCellState> waveStates;
            if (!waveEngine.downloadActiveSurfaceStates(waveStates)) {
                waveEngine.shutdown();
                return false;
            }
            for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
                const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
                const float halfSpanMeters = 256.0f * spacingMeters;
                const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
                    const float northMeters = (static_cast<float>(northCell) + 0.5f) * spacingMeters - halfSpanMeters;
                    for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                        const float eastMeters = (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                        auto& cell = waveStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                        const float primaryWaveMeters =
                            1.85f * std::sin(eastMeters * 0.42f + northMeters * 0.17f) +
                            0.75f * std::cos(northMeters * 0.65f - eastMeters * 0.25f);
                        const float fluidDepthMeters = std::max(0.5f, referenceDepthMeters + primaryWaveMeters);
                        cell.fluidDepthMeters = fluidDepthMeters;
                        cell.bedrockElevationMeters = 0.0f;
                        cell.temperatureKelvin = 2250.0f;
                        cell.depthTemperatureProduct = fluidDepthMeters * (2250.0f + 400000.0f / 1200.0f);
                        cell.depthTemperatureProductLow = 0.0f;
                        cell.solidFraction = 0.0f;
                        cell.gpuMaterialIndex = magmaMaterialSlot;
                        cell.thermodynamicMaterialIndex = magmaMaterialSlot;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                        cell.momentumEastMetersSquaredPerSecond = -4.2f * fluidDepthMeters;
                        cell.momentumNorthMetersSquaredPerSecond = -1.6f * fluidDepthMeters;
                    }
                }
            }
            if (!waveEngine.uploadSurfaceStatesBlocking(waveStates)) {
                waveEngine.shutdown();
                return false;
            }

            waveWorld.cameraState.isWalkModeEnabled = true;
            waveWorld.cameraState.surfaceYawRadians = 0.35f;
            waveWorld.cameraState.surfacePitchRadians = -0.15f;
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 2.5f + eyeHeightMeters, 0.0f};
            waveWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            waveWorld.playerLocomotion.isGrounded = false;
            dispatchBlockingProbe(0.0);
            waveWorld.cameraState.surfacePositionMeters.y =
                waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters + eyeHeightMeters;

            constexpr int kTotalWaveFrames = 600;
            constexpr double kWaveStepDeltaSeconds = 1.0 / 30.0;
            constexpr float kNearPlaneClearanceMeters = 0.08f;
            float minimumEyeClearanceMeters = 1.0e9f;
            float minimumObservedSurfaceMeters = 1.0e9f;
            float maximumObservedSurfaceMeters = -1.0e9f;
            double totalCpuLocomotionMicroseconds = 0.0;
            const auto waveLoopStartTime = std::chrono::steady_clock::now();

            for (int frameIndex = 0; frameIndex < kTotalWaveFrames; ++frameIndex) {
                waveEngine.pollCompletedReadbacks(waveWorld, false);
                const float currentSurfaceMeters = waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
                minimumObservedSurfaceMeters = std::min(minimumObservedSurfaceMeters, currentSurfaceMeters);
                maximumObservedSurfaceMeters = std::max(maximumObservedSurfaceMeters, currentSurfaceMeters);

                player::PlayerLocomotionCommand waveCommand{};
                if (frameIndex >= 300) {
                    waveCommand.forwardInput = 1.0f;
                    waveCommand.sprintHeld = true;
                }
                const auto locomotionStartTime = std::chrono::steady_clock::now();
                player::stepPlayerLocomotion(waveWorld, waveCommand, kWaveStepDeltaSeconds);
                totalCpuLocomotionMicroseconds +=
                    std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - locomotionStartTime).count();

                const float eyeClearanceMeters =
                    waveWorld.cameraState.surfacePositionMeters.y -
                    waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
                minimumEyeClearanceMeters = std::min(minimumEyeClearanceMeters, eyeClearanceMeters);

                const auto frameRay = camera::computeCameraRayFromNormalizedScreen(
                    waveWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
                );
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                waveEngine.dispatchFrameSimulation(
                    commandBuffer, waveWorld, kWaveStepDeltaSeconds, frameRay.origin, frameRay.directionUnit, false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                waveEngine.trackSubmittedFence(fence, false);
            }
            waveEngine.pollCompletedReadbacks(waveWorld, true);
            const double waveLoopTotalMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - waveLoopStartTime).count();
            const double averageFrameMilliseconds = waveLoopTotalMilliseconds / static_cast<double>(kTotalWaveFrames);
            const double averageCpuLocomotionMicroseconds =
                totalCpuLocomotionMicroseconds / static_cast<double>(kTotalWaveFrames);
            const float finalEyeClearanceMeters =
                waveWorld.cameraState.surfacePositionMeters.y -
                waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
            const float observedWaveRangeMeters = maximumObservedSurfaceMeters - minimumObservedSurfaceMeters;

            if (minimumEyeClearanceMeters < kNearPlaneClearanceMeters ||
                finalEyeClearanceMeters < kNearPlaneClearanceMeters ||
                observedWaveRangeMeters < 0.20f) {
                const auto& finalProbe = waveWorld.latestSurfaceProbeResult;
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 20s molten wave walk): minEyeClear=%.3f m finalEyeClear=%.3f m waveRange=%.3f m | cam=(%.2f,%.2f,%.2f) footH=%.2f centerH=%.2f solid=%.2f mobDepth=%.2f dhdt=%.2f mat=%.0f temp=%.1f vy=%.2f grounded=%d patchValid=%.0f\n",
                    minimumEyeClearanceMeters, finalEyeClearanceMeters, observedWaveRangeMeters,
                    waveWorld.cameraState.surfacePositionMeters.x,
                    waveWorld.cameraState.surfacePositionMeters.y,
                    waveWorld.cameraState.surfacePositionMeters.z,
                    finalProbe.playerFootSurfaceHeightMeters,
                    finalProbe.footCenterSurfaceHeightMeters,
                    finalProbe.footSolidFraction,
                    finalProbe.footMobileFluidDepthMeters,
                    finalProbe.footSurfaceRateMetersPerSecond,
                    finalProbe.footGpuMaterialIndex,
                    finalProbe.footTemperatureKelvin,
                    waveWorld.playerLocomotion.verticalVelocityMetersPerSecond,
                    waveWorld.playerLocomotion.isGrounded ? 1 : 0,
                    finalProbe.patchValidFlag
                );
                waveEngine.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #127 20s molten wave walk/idle (600 frames @ 30Hz): minEyeClear=%.3f m finalEyeClear=%.3f m waveRange=%.2f m | avgFrame=%.3f ms cpuLoco=%.2f us\n",
                minimumEyeClearanceMeters, finalEyeClearanceMeters, observedWaveRangeMeters,
                averageFrameMilliseconds, averageCpuLocomotionMicroseconds
            );
        }

        // 3b. Low-altitude Fly sweep directly into a steep +3.5 m liquid wave crest:
        //     must ride smoothly over the wave crest while maintaining eyeY >= localWaveSurfaceY + 0.08 m.
        {
            waveWorld.pendingGpuShiftEastMeters = 0.0;
            waveWorld.pendingGpuShiftNorthMeters = 0.0;
            std::vector<gpu::GpuSurfaceCellState> crestStates;
            if (!waveEngine.downloadActiveSurfaceStates(crestStates)) {
                waveEngine.shutdown();
                return false;
            }
            for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
                const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
                const float halfSpanMeters = 256.0f * spacingMeters;
                const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
                    for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                        const float eastMeters = (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                        auto& cell = crestStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                        const float crestAdditionMeters = (eastMeters >= 1.25f) ? 3.5f : 0.0f;
                        cell.fluidDepthMeters = referenceDepthMeters + crestAdditionMeters;
                        cell.bedrockElevationMeters = 0.0f;
                        cell.temperatureKelvin = 2250.0f;
                        cell.depthTemperatureProduct = cell.fluidDepthMeters * (2250.0f + 400000.0f / 1200.0f);
                        cell.depthTemperatureProductLow = 0.0f;
                        cell.solidFraction = 0.0f;
                        cell.gpuMaterialIndex = magmaMaterialSlot;
                        cell.thermodynamicMaterialIndex = magmaMaterialSlot;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                        cell.momentumEastMetersSquaredPerSecond = 0.0f;
                        cell.momentumNorthMetersSquaredPerSecond = 0.0f;
                    }
                }
            }
            if (!waveEngine.uploadSurfaceStatesBlocking(crestStates)) {
                waveEngine.shutdown();
                return false;
            }

            waveWorld.cameraState.isWalkModeEnabled = false;
            waveWorld.cameraState.surfaceYawRadians = 0.0f;
            waveWorld.cameraState.surfacePitchRadians = 0.0f;
            waveWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 18.0f;
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.25f + eyeHeightMeters, 0.0f};
            float minimumFlyEyeClearanceMeters = 1.0e9f;
            for (int stepIndex = 0; stepIndex < 12; ++stepIndex) {
                dispatchBlockingProbe(0.0);
                player::PlayerLocomotionCommand flyRightCommand{};
                flyRightCommand.rightInput = 1.0f;
                player::stepPlayerLocomotion(waveWorld, flyRightCommand, 1.0 / 60.0);
                dispatchBlockingProbe(0.0);
                const float eyeClearanceMeters =
                    waveWorld.cameraState.surfacePositionMeters.y -
                    waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
                minimumFlyEyeClearanceMeters = std::min(minimumFlyEyeClearanceMeters, eyeClearanceMeters);
            }
            const float endEastMeters = waveWorld.cameraState.surfacePositionMeters.x;
            const float endFeetElevationMeters = waveWorld.cameraState.surfacePositionMeters.y - eyeHeightMeters;
            if (endEastMeters < 2.5f || endFeetElevationMeters < 3.60f || minimumFlyEyeClearanceMeters < 0.08f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 low-alt Fly wave crest): endEast=%.2f m endFeet=%.2f m minEyeClear=%.3f m\n",
                    endEastMeters, endFeetElevationMeters, minimumFlyEyeClearanceMeters
                );
                waveEngine.shutdown();
                return false;
            }
            waveWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
            std::printf(
                "[test-gpu] #127 low-alt Fly sweep over +3.5 m liquid crest: endEast=%.2f m endFeet=%.2f m minEyeClear=%.2f m\n",
                endEastMeters, endFeetElevationMeters, minimumFlyEyeClearanceMeters
            );
        }

        // 3c. Density-coupled Archimedes buoyancy equilibrium:
        //     ~2900 kg/m^3 silicate magma floats dramatically higher than ~998 kg/m^3 water,
        //     and shallow 0.70 m submergence in magma immediately lifts upward (no 1.0 m dead-zone).
        {
            auto measureEquilibriumDraft = [&](float materialSlot, float temperatureKelvin, float enthalpyKelvin,
                                               float& outShallowRiseMeters) -> float {
                std::vector<gpu::GpuSurfaceCellState> fluidStates;
                if (!waveEngine.downloadActiveSurfaceStates(fluidStates)) {
                    return -1.0f;
                }
                for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
                    const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                    const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                    for (std::size_t cellIndex = 0U; cellIndex < 512U * 512U; ++cellIndex) {
                        auto& cell = fluidStates[domainBase + cellIndex];
                        cell.fluidDepthMeters = referenceDepthMeters;
                        cell.bedrockElevationMeters = 0.0f;
                        cell.temperatureKelvin = temperatureKelvin;
                        cell.depthTemperatureProduct = referenceDepthMeters * enthalpyKelvin;
                        cell.depthTemperatureProductLow = 0.0f;
                        // The hydrostatic fixture starts at rest after the moving-wave checks.
                        cell.depthRateMetersPerSecond = 0.0f;
                        cell.solidFraction = 0.0f;
                        cell.gpuMaterialIndex = materialSlot;
                        cell.thermodynamicMaterialIndex = materialSlot;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                        cell.momentumEastMetersSquaredPerSecond = 0.0f;
                        cell.momentumNorthMetersSquaredPerSecond = 0.0f;
                    }
                }
                if (!waveEngine.uploadSurfaceStatesBlocking(fluidStates)) {
                    return -1.0f;
                }

                waveWorld.cameraState.isWalkModeEnabled = true;
                waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, eyeHeightMeters, 0.0f};
                dispatchBlockingProbe(0.0);
                const float surfaceMeters = waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;

                // Test shallow 0.70 m submergence (inside old 1.0 m dead-zone).
                waveWorld.cameraState.surfacePositionMeters.y = (surfaceMeters - 0.70f) + eyeHeightMeters;
                waveWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
                waveWorld.playerLocomotion.isGrounded = false;
                player::PlayerLocomotionCommand idleCommand{};
                for (int frameIndex = 0; frameIndex < 30; ++frameIndex) {
                    player::stepPlayerLocomotion(waveWorld, idleCommand, 1.0 / 60.0);
                }
                outShallowRiseMeters = (waveWorld.cameraState.surfacePositionMeters.y - eyeHeightMeters) - (surfaceMeters - 0.70f);

                // Settle to hydrostatic equilibrium over 3.0 seconds (180 frames @ 60 Hz).
                for (int frameIndex = 0; frameIndex < 150; ++frameIndex) {
                    player::stepPlayerLocomotion(waveWorld, idleCommand, 1.0 / 60.0);
                }
                const float settledFeetMeters = waveWorld.cameraState.surfacePositionMeters.y - eyeHeightMeters;
                return surfaceMeters - settledFeetMeters;
            };

            float magmaShallowRiseMeters = 0.0f;
            float waterShallowRiseMeters = 0.0f;
            const float magmaEquilibriumDraftMeters = measureEquilibriumDraft(
                magmaMaterialSlot, 2250.0f, 2250.0f + 400000.0f / 1200.0f, magmaShallowRiseMeters
            );
            const float waterEquilibriumDraftMeters = measureEquilibriumDraft(
                waterMaterialSlot, 293.15f, 293.15f + 333500.0f / 4182.0f, waterShallowRiseMeters
            );
            if (magmaShallowRiseMeters <= 0.10f ||
                magmaEquilibriumDraftMeters < 0.25f || magmaEquilibriumDraftMeters > 0.60f ||
                waterEquilibriumDraftMeters < 1.00f || waterEquilibriumDraftMeters > 1.40f ||
                (waterEquilibriumDraftMeters - magmaEquilibriumDraftMeters) < 0.55f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 Archimedes density buoyancy): magmaDraft=%.3f m (shallowRise=%.3f m) waterDraft=%.3f m\n",
                    magmaEquilibriumDraftMeters, magmaShallowRiseMeters, waterEquilibriumDraftMeters
                );
                waveEngine.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #127 Archimedes density buoyancy: magmaDraft=%.3f m (shallowRise=+%.3f m) | waterDraft=%.3f m (delta=+%.3f m)\n",
                magmaEquilibriumDraftMeters, magmaShallowRiseMeters,
                waterEquilibriumDraftMeters, waterEquilibriumDraftMeters - magmaEquilibriumDraftMeters
            );
        }

        // 3d. Dynamic solid terrain rising > 0.28 m directly beneath the player capsule lifts player cleanly.
        {
            std::vector<gpu::GpuSurfaceCellState> upliftStates;
            if (!waveEngine.downloadActiveSurfaceStates(upliftStates)) {
                waveEngine.shutdown();
                return false;
            }
            for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
                const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                for (std::size_t cellIndex = 0U; cellIndex < 512U * 512U; ++cellIndex) {
                    auto& cell = upliftStates[domainBase + cellIndex];
                    cell.fluidDepthMeters = referenceDepthMeters;
                    cell.bedrockElevationMeters = 1.20f;
                    cell.temperatureKelvin = 320.0f;
                    cell.solidFraction = 1.0f;
                    cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                }
            }
            if (!waveEngine.uploadSurfaceStatesBlocking(upliftStates)) {
                waveEngine.shutdown();
                return false;
            }
            waveWorld.cameraState.isWalkModeEnabled = true;
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, eyeHeightMeters, 0.0f};
            waveWorld.playerLocomotion.isGrounded = true;
            waveWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            dispatchBlockingProbe(0.0);
            player::PlayerLocomotionCommand idleCommand{};
            player::stepPlayerLocomotion(waveWorld, idleCommand, 1.0 / 60.0);
            const float liftedFeetMeters = waveWorld.cameraState.surfacePositionMeters.y - eyeHeightMeters;
            if (liftedFeetMeters < 1.15f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 dynamic solid uplift > 0.28 m): liftedFeet=%.3f m (expected >= 1.15 m)\n",
                    liftedFeetMeters
                );
                waveEngine.shutdown();
                return false;
            }
            std::printf("[test-gpu] #127 dynamic solid uplift (+1.20 m): liftedFeet=%.3f m (PASS)\n", liftedFeetMeters);
        }

        // 3e. Intentional C-dive sub-surface rendering safety: looking upward from 1.5 m below the surface
        //     renders physical underside / bulk fluid radiance with ZERO black/starfield void pixels.
        {
            render::world::WorldRenderer worldRenderer;
            if (!worldRenderer.initialize(graphicsDevice)) {
                waveEngine.shutdown();
                return false;
            }

            constexpr std::uint32_t kOffscreenWidthPixels = 128U;
            constexpr std::uint32_t kOffscreenHeightPixels = 72U;
            const SDL_GPUTextureFormat colorFormat = graphicsDevice.swapchainFormat();
            const bool isBlueGreenRedAlpha =
                (colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
                 colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);

            SDL_GPUTextureCreateInfo colorInfo{};
            colorInfo.type = SDL_GPU_TEXTURETYPE_2D;
            colorInfo.format = colorFormat;
            colorInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
            colorInfo.width = kOffscreenWidthPixels;
            colorInfo.height = kOffscreenHeightPixels;
            colorInfo.layer_count_or_depth = 1U;
            colorInfo.num_levels = 1U;
            colorInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

            SDL_GPUTextureCreateInfo depthInfo{};
            depthInfo.type = SDL_GPU_TEXTURETYPE_2D;
            depthInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
            depthInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
            depthInfo.width = kOffscreenWidthPixels;
            depthInfo.height = kOffscreenHeightPixels;
            depthInfo.layer_count_or_depth = 1U;
            depthInfo.num_levels = 1U;
            depthInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

            SDL_GPUTexture* colorTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorInfo);
            SDL_GPUTexture* depthTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthInfo);
            SDL_GPUTransferBufferCreateInfo downloadInfo{
                SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                kOffscreenWidthPixels * kOffscreenHeightPixels * 4U,
                0U,
            };
            SDL_GPUTransferBuffer* downloadBuffer =
                SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &downloadInfo);

            bool renderCheckPassed = (colorTexture != nullptr && depthTexture != nullptr && downloadBuffer != nullptr);
            auto renderSubmergedFluidCheck = [&](float materialSlot, float temperatureKelvin, float enthalpyKelvin,
                                                 double atmosphericPressurePascals,
                                                 double& outMeanRed, double& outMeanBlue,
                                                 std::uint32_t& outDarkVoidPixelCount) -> bool {
                std::vector<gpu::GpuSurfaceCellState> fluidStates;
                if (!waveEngine.downloadActiveSurfaceStates(fluidStates)) {
                    return false;
                }
                for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
                    const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                    const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                    for (std::size_t cellIndex = 0U; cellIndex < 512U * 512U; ++cellIndex) {
                        auto& cell = fluidStates[domainBase + cellIndex];
                        cell.fluidDepthMeters = referenceDepthMeters;
                        cell.bedrockElevationMeters = 0.0f;
                        cell.temperatureKelvin = temperatureKelvin;
                        cell.depthTemperatureProduct = referenceDepthMeters * enthalpyKelvin;
                        cell.depthTemperatureProductLow = 0.0f;
                        cell.solidFraction = 0.0f;
                        cell.gpuMaterialIndex = materialSlot;
                        cell.thermodynamicMaterialIndex = materialSlot;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                    }
                }
                if (!waveEngine.uploadSurfaceStatesBlocking(fluidStates)) {
                    return false;
                }
                waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals = atmosphericPressurePascals;
                waveWorld.cameraState.isWalkModeEnabled = true;
                waveWorld.cameraState.surfaceYawRadians = 0.0f;
                waveWorld.cameraState.surfacePitchRadians = 0.75f; // Looking upward at wave underside!
                waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.0f, 0.0f};
                dispatchBlockingProbe(0.0);
                const float surfaceMeters = waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
                waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, surfaceMeters - 1.5f, 0.0f};
                dispatchBlockingProbe(0.0);

                const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
                    waveWorld.cameraState.verticalFieldOfViewRadians,
                    static_cast<float>(kOffscreenWidthPixels) / static_cast<float>(kOffscreenHeightPixels),
                    0.08f,
                    5000000.0f
                );
                const glm::mat4 viewMatrix =
                    camera::computeCameraViewMatrix(waveWorld.cameraState, camera::ViewMode::SurfaceVoxels);
                const glm::mat4 viewProjectionMatrix = projectionMatrix * viewMatrix;
                SDL_GPUCommandBuffer* renderCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                worldRenderer.drawWorld(
                    renderCommandBuffer,
                    colorTexture,
                    depthTexture,
                    {kOffscreenWidthPixels, kOffscreenHeightPixels},
                    waveEngine,
                    waveWorld,
                    viewProjectionMatrix,
                    waveWorld.cameraState.surfacePositionMeters,
                    glm::normalize(glm::vec3{0.25f, 0.90f, 0.35f})
                );
                SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(renderCommandBuffer);
                SDL_GPUTextureRegion sourceRegion{
                    colorTexture, 0U, 0U, 0U, 0U, 0U, kOffscreenWidthPixels, kOffscreenHeightPixels, 1U
                };
                SDL_GPUTextureTransferInfo destinationInfo{
                    downloadBuffer, 0U, kOffscreenWidthPixels, kOffscreenHeightPixels
                };
                SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
                SDL_EndGPUCopyPass(copyPass);
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(renderCommandBuffer);
                worldRenderer.resolveHorizonSubmission(renderCommandBuffer, fence != nullptr);
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);

                const auto* mappedPixels =
                    static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer, false));
                if (mappedPixels == nullptr) {
                    return false;
                }
                double sumRed = 0.0;
                double sumBlue = 0.0;
                std::uint32_t darkVoidPixels = 0U;
                constexpr std::uint32_t kPixelCount = kOffscreenWidthPixels * kOffscreenHeightPixels;
                for (std::uint32_t pixelIndex = 0U; pixelIndex < kPixelCount; ++pixelIndex) {
                    const std::size_t byteOffset = static_cast<std::size_t>(pixelIndex) * 4U;
                    const double red = static_cast<double>(isBlueGreenRedAlpha ? mappedPixels[byteOffset + 2U] : mappedPixels[byteOffset + 0U]);
                    const double green = static_cast<double>(mappedPixels[byteOffset + 1U]);
                    const double blue = static_cast<double>(isBlueGreenRedAlpha ? mappedPixels[byteOffset + 0U] : mappedPixels[byteOffset + 2U]);
                    const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
                    sumRed += red;
                    sumBlue += blue;
                    if (luminance < 4.0) {
                        ++darkVoidPixels;
                    }
                }
                SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
                outMeanRed = sumRed / static_cast<double>(kPixelCount);
                outMeanBlue = sumBlue / static_cast<double>(kPixelCount);
                outDarkVoidPixelCount = darkVoidPixels;
                return true;
            };

            double magmaMeanRed = 0.0, magmaMeanBlue = 0.0;
            std::uint32_t magmaDarkPixels = 0U;
            double waterMeanRed = 0.0, waterMeanBlue = 0.0;
            std::uint32_t waterDarkPixels = 0U;
            if (renderCheckPassed) {
                renderCheckPassed =
                    renderSubmergedFluidCheck(magmaMaterialSlot, 2250.0f, 2250.0f + 400000.0f / 1200.0f, 0.0,
                                              magmaMeanRed, magmaMeanBlue, magmaDarkPixels) &&
                    renderSubmergedFluidCheck(waterMaterialSlot, 293.15f, 293.15f + 333500.0f / 4182.0f, 101325.0,
                                              waterMeanRed, waterMeanBlue, waterDarkPixels);
            }

            if (downloadBuffer != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
            if (depthTexture != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTexture);
            if (colorTexture != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTexture);
            worldRenderer.shutdown();

            if (!renderCheckPassed || magmaDarkPixels > 0U || magmaMeanRed < 40.0 ||
                magmaMeanRed <= magmaMeanBlue + 20.0 || waterDarkPixels > 0U || waterMeanBlue < 15.0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 sub-surface underside render): magma(R=%.1f B=%.1f void=%u) water(R=%.1f B=%.1f void=%u)\n",
                    magmaMeanRed, magmaMeanBlue, magmaDarkPixels, waterMeanRed, waterMeanBlue, waterDarkPixels
                );
                waveEngine.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #127 sub-surface underside render (1.5 m below waves): magma(R=%.1f B=%.1f void=%u) | water(R=%.1f B=%.1f void=%u)\n",
                magmaMeanRed, magmaMeanBlue, magmaDarkPixels, waterMeanRed, waterMeanBlue, waterDarkPixels
            );
        }

        // 3f. #127 P2 Finding 1 regression: narrow 0.50 m wide +3.50 m liquid wave crest in E in [0.50, 1.00] m
        //     over -4.0 m seabed crossed by a single boosted Fly frame (E = 0 -> 1.50 m, dt = 1/30 s, eye = 1.87 m).
        //     Swept wave-height collision must lift the camera cleanly ABOVE the +3.50 m mid-step crest!
        {
            waveWorld.pendingGpuShiftEastMeters = 0.0;
            waveWorld.pendingGpuShiftNorthMeters = 0.0;
            std::vector<gpu::GpuSurfaceCellState> narrowCrestStates;
            if (!waveEngine.downloadActiveSurfaceStates(narrowCrestStates)) {
                waveEngine.shutdown();
                return false;
            }
            for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
                const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
                const float halfSpanMeters = 256.0f * spacingMeters;
                const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
                    for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                        const float eastMeters = (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                        auto& cell = narrowCrestStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                        const bool inNarrowCrest = (eastMeters >= 0.50f && eastMeters < 1.00f);
                        cell.bedrockElevationMeters = 0.0f;
                        cell.fluidDepthMeters = referenceDepthMeters + (inNarrowCrest ? 3.50f : 0.0f);
                        cell.temperatureKelvin = 2250.0f;
                        cell.depthTemperatureProduct = cell.fluidDepthMeters * (2250.0f + 400000.0f / 1200.0f);
                        cell.depthTemperatureProductLow = 0.0f;
                        cell.solidFraction = 0.0f;
                        cell.gpuMaterialIndex = magmaMaterialSlot;
                        cell.thermodynamicMaterialIndex = magmaMaterialSlot;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                        cell.momentumEastMetersSquaredPerSecond = 0.0f;
                        cell.momentumNorthMetersSquaredPerSecond = 0.0f;
                    }
                }
            }
            if (!waveEngine.uploadSurfaceStatesBlocking(narrowCrestStates)) {
                waveEngine.shutdown();
                return false;
            }
            waveWorld.cameraState.isWalkModeEnabled = false;
            waveWorld.cameraState.surfaceYawRadians = 0.0f;
            waveWorld.cameraState.surfacePitchRadians = 0.0f;
            waveWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 1.87f, 0.0f};
            dispatchBlockingProbe(0.0);

            player::PlayerLocomotionCommand singleBoostedFlyEast{};
            singleBoostedFlyEast.rightInput = 1.0f;
            singleBoostedFlyEast.boostHeld = true;
            player::stepPlayerLocomotion(waveWorld, singleBoostedFlyEast, 1.0 / 30.0);
            const float postStepEastMeters = waveWorld.cameraState.surfacePositionMeters.x;
            const float postStepEyeElevationMeters = waveWorld.cameraState.surfacePositionMeters.y;
            const float postStepFeetElevationMeters = postStepEyeElevationMeters - eyeHeightMeters;
            if (postStepEastMeters < 1.25f || postStepFeetElevationMeters < 3.60f ||
                postStepEyeElevationMeters < 3.50f + 0.08f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 P2 Finding 1 narrow 0.50m Fly wave crest): endEast=%.3f m endFeet=%.3f m endEye=%.3f m (expected feet>=3.60 m)\n",
                    postStepEastMeters, postStepFeetElevationMeters, postStepEyeElevationMeters
                );
                waveEngine.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #127 P2 Finding 1 narrow 0.50m +3.50m Fly crest (1 frame): endEast=%.2f m endFeet=%.2f m endEye=%.2f m (PASS)\n",
                postStepEastMeters, postStepFeetElevationMeters, postStepEyeElevationMeters
            );
        }

        // 3g. #127 P2 Finding 2 regression: shallow submergence INSIDE the 8 cm camera near plane
        //     (2 cm, 5 cm, 15 cm, 1.50 m below flat surface) looking steeply upward (pitch = 1.45 rad)
        //     must render ZERO dark/starfield void pixels across the entire transition in both magma & water.
        {
            render::world::WorldRenderer transitionRenderer;
            if (!transitionRenderer.initialize(graphicsDevice)) {
                waveEngine.shutdown();
                return false;
            }
            constexpr std::uint32_t kTransitionWidthPixels = 128U;
            constexpr std::uint32_t kTransitionHeightPixels = 72U;
            const SDL_GPUTextureFormat colorFormat = graphicsDevice.swapchainFormat();
            const bool isBlueGreenRedAlpha =
                (colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
                 colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);

            SDL_GPUTextureCreateInfo colorInfo{};
            colorInfo.type = SDL_GPU_TEXTURETYPE_2D;
            colorInfo.format = colorFormat;
            colorInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
            colorInfo.width = kTransitionWidthPixels;
            colorInfo.height = kTransitionHeightPixels;
            colorInfo.layer_count_or_depth = 1U;
            colorInfo.num_levels = 1U;
            colorInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

            SDL_GPUTextureCreateInfo depthInfo = colorInfo;
            depthInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
            depthInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;

            SDL_GPUTexture* colorTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorInfo);
            SDL_GPUTexture* depthTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthInfo);
            SDL_GPUTransferBufferCreateInfo downloadInfo{
                SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                kTransitionWidthPixels * kTransitionHeightPixels * 4U,
                0U,
            };
            SDL_GPUTransferBuffer* downloadBuffer =
                SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &downloadInfo);

            bool transitionOk = (colorTexture != nullptr && depthTexture != nullptr && downloadBuffer != nullptr);
            auto verifySubmergenceDepthSweep = [&](float materialSlot, float temperatureKelvin, float enthalpyKelvin,
                                                   double atmosphericPressurePascals, const char* fluidLabel) -> bool {
                std::vector<gpu::GpuSurfaceCellState> flatFluidStates;
                if (!waveEngine.downloadActiveSurfaceStates(flatFluidStates)) {
                    return false;
                }
                for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
                    const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                    const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                    for (std::size_t cellIndex = 0U; cellIndex < 512U * 512U; ++cellIndex) {
                        auto& cell = flatFluidStates[domainBase + cellIndex];
                        cell.fluidDepthMeters = referenceDepthMeters;
                        cell.bedrockElevationMeters = 0.0f;
                        cell.temperatureKelvin = temperatureKelvin;
                        cell.depthTemperatureProduct = referenceDepthMeters * enthalpyKelvin;
                        cell.depthTemperatureProductLow = 0.0f;
                        cell.solidFraction = 0.0f;
                        cell.gpuMaterialIndex = materialSlot;
                        cell.thermodynamicMaterialIndex = materialSlot;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                    }
                }
                if (!waveEngine.uploadSurfaceStatesBlocking(flatFluidStates)) {
                    return false;
                }
                waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals = atmosphericPressurePascals;
                waveWorld.cameraState.isWalkModeEnabled = true;
                waveWorld.cameraState.surfaceYawRadians = 0.0f;
                waveWorld.cameraState.surfacePitchRadians = 1.45f; // Nearly straight up at clipped near-plane ceiling!
                waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.0f, 0.0f};
                dispatchBlockingProbe(0.0);
                const float surfaceMeters = waveWorld.latestSurfaceProbeResult.footCenterSurfaceHeightMeters;

                for (const float depthBelowSurfaceMeters : {0.02f, 0.05f, 0.15f, 1.50f}) {
                    waveWorld.cameraState.surfacePositionMeters =
                        glm::vec3{0.0f, surfaceMeters - depthBelowSurfaceMeters, 0.0f};
                    dispatchBlockingProbe(0.0);
                    const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
                        waveWorld.cameraState.verticalFieldOfViewRadians,
                        static_cast<float>(kTransitionWidthPixels) / static_cast<float>(kTransitionHeightPixels),
                        0.08f, // Exact shipping near plane
                        5000000.0f
                    );
                    const glm::mat4 viewMatrix =
                        camera::computeCameraViewMatrix(waveWorld.cameraState, camera::ViewMode::SurfaceVoxels);
                    const glm::mat4 viewProjectionMatrix = projectionMatrix * viewMatrix;

                    SDL_GPUCommandBuffer* renderCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    transitionRenderer.drawWorld(
                        renderCommandBuffer,
                        colorTexture,
                        depthTexture,
                        {kTransitionWidthPixels, kTransitionHeightPixels},
                        waveEngine,
                        waveWorld,
                        viewProjectionMatrix,
                        waveWorld.cameraState.surfacePositionMeters,
                        glm::normalize(glm::vec3{0.25f, 0.90f, 0.35f})
                    );
                    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(renderCommandBuffer);
                    SDL_GPUTextureRegion sourceRegion{
                        colorTexture, 0U, 0U, 0U, 0U, 0U, kTransitionWidthPixels, kTransitionHeightPixels, 1U
                    };
                    SDL_GPUTextureTransferInfo destinationInfo{
                        downloadBuffer, 0U, kTransitionWidthPixels, kTransitionHeightPixels
                    };
                    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
                    SDL_EndGPUCopyPass(copyPass);
                    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(renderCommandBuffer);
                    transitionRenderer.resolveHorizonSubmission(renderCommandBuffer, fence != nullptr);
                    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                    SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);

                    const auto* mappedPixels = static_cast<const std::uint8_t*>(
                        SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer, false)
                    );
                    if (mappedPixels == nullptr) {
                        return false;
                    }
                    std::uint32_t darkVoidPixels = 0U;
                    constexpr std::uint32_t kPixelCount = kTransitionWidthPixels * kTransitionHeightPixels;
                    for (std::uint32_t pixelIndex = 0U; pixelIndex < kPixelCount; ++pixelIndex) {
                        const std::size_t byteOffset = static_cast<std::size_t>(pixelIndex) * 4U;
                        const double red = static_cast<double>(
                            isBlueGreenRedAlpha ? mappedPixels[byteOffset + 2U] : mappedPixels[byteOffset + 0U]
                        );
                        const double green = static_cast<double>(mappedPixels[byteOffset + 1U]);
                        const double blue = static_cast<double>(
                            isBlueGreenRedAlpha ? mappedPixels[byteOffset + 0U] : mappedPixels[byteOffset + 2U]
                        );
                        const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
                        if (luminance < 4.0) {
                            ++darkVoidPixels;
                        }
                    }
                    SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
                    if (darkVoidPixels > 0U) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#127 P2 Finding 2 %s @ %.2fm pitch=1.45): darkVoidPixels=%u/%u\n",
                            fluidLabel, depthBelowSurfaceMeters, darkVoidPixels, kPixelCount
                        );
                        return false;
                    }
                }
                return true;
            };

            if (transitionOk) {
                transitionOk =
                    verifySubmergenceDepthSweep(
                        magmaMaterialSlot, 2250.0f, 2250.0f + 400000.0f / 1200.0f, 0.0, "magma"
                    ) &&
                    verifySubmergenceDepthSweep(
                        waterMaterialSlot, 293.15f, 293.15f + 333500.0f / 4182.0f, 101325.0, "water"
                    );
            }
            if (transitionOk) {
                // #127 review P2 regression: moving between a +2.0 m ridge (E=1.25 m) and 0.0 m trough
                // (E=0.00 m) with a single delayed probe readback must derive submergence from the
                // camera's own patch column — never painting the sky with magma when 50 cm above local
                // surface, while still covering shallow 2 cm submergence when entering the ridge.
                auto renderAndMeasureSkyLuminance = [&](double& meanLuminanceOut, std::uint32_t& darkPixelCountOut) -> bool {
                    const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
                        waveWorld.cameraState.verticalFieldOfViewRadians,
                        static_cast<float>(kTransitionWidthPixels) / static_cast<float>(kTransitionHeightPixels),
                        0.08f,
                        5000000.0f
                    );
                    const glm::mat4 viewMatrix =
                        camera::computeCameraViewMatrix(waveWorld.cameraState, camera::ViewMode::SurfaceVoxels);
                    const glm::mat4 viewProjectionMatrix = projectionMatrix * viewMatrix;

                    SDL_GPUCommandBuffer* renderCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    transitionRenderer.drawWorld(
                        renderCommandBuffer,
                        colorTexture,
                        depthTexture,
                        {kTransitionWidthPixels, kTransitionHeightPixels},
                        waveEngine,
                        waveWorld,
                        viewProjectionMatrix,
                        waveWorld.cameraState.surfacePositionMeters,
                        glm::normalize(glm::vec3{0.25f, 0.90f, 0.35f})
                    );
                    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(renderCommandBuffer);
                    SDL_GPUTextureRegion sourceRegion{
                        colorTexture, 0U, 0U, 0U, 0U, 0U, kTransitionWidthPixels, kTransitionHeightPixels, 1U
                    };
                    SDL_GPUTextureTransferInfo destinationInfo{
                        downloadBuffer, 0U, kTransitionWidthPixels, kTransitionHeightPixels
                    };
                    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
                    SDL_EndGPUCopyPass(copyPass);
                    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(renderCommandBuffer);
                    transitionRenderer.resolveHorizonSubmission(renderCommandBuffer, fence != nullptr);
                    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                    SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);

                    const auto* mappedPixels = static_cast<const std::uint8_t*>(
                        SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer, false)
                    );
                    if (mappedPixels == nullptr) {
                        return false;
                    }
                    double luminanceSum = 0.0;
                    std::uint32_t darkPixels = 0U;
                    constexpr std::uint32_t kPixelCount = kTransitionWidthPixels * kTransitionHeightPixels;
                    for (std::uint32_t pixelIndex = 0U; pixelIndex < kPixelCount; ++pixelIndex) {
                        const std::size_t byteOffset = static_cast<std::size_t>(pixelIndex) * 4U;
                        const double red = static_cast<double>(
                            isBlueGreenRedAlpha ? mappedPixels[byteOffset + 2U] : mappedPixels[byteOffset + 0U]
                        );
                        const double green = static_cast<double>(mappedPixels[byteOffset + 1U]);
                        const double blue = static_cast<double>(
                            isBlueGreenRedAlpha ? mappedPixels[byteOffset + 0U] : mappedPixels[byteOffset + 2U]
                        );
                        const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
                        luminanceSum += luminance;
                        if (luminance < 4.0) {
                            ++darkPixels;
                        }
                    }
                    SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
                    meanLuminanceOut = luminanceSum / static_cast<double>(kPixelCount);
                    darkPixelCountOut = darkPixels;
                    return true;
                };

                auto verifyDelayedRidgeAndTroughTransition = [&](float materialSlot,
                                                                 float temperatureKelvin,
                                                                 float enthalpyKelvin,
                                                                 double atmosphericPressurePascals,
                                                                 const char* fluidLabel) -> bool {
                    std::vector<engine::gpu::GpuSurfaceCellState> ridgeFluidStates(
                        engine::gpu::gpuSurfaceDomainCount * 512U * 512U
                    );
                    const float planetReferenceDepthMeters =
                        static_cast<float>(waveWorld.planetConfiguration.referenceFluidDepthMeters);
                    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                        const float referenceDepthMeters =
                            static_cast<float>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
                        const float spacingMeters =
                            static_cast<float>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
                        const float halfSpanMeters = 256.0f * spacingMeters;
                        const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                        for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
                            for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                                const float eastMeters =
                                    (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                                const float waveHeightOffsetMeters =
                                    (domainIndex == 0U && eastMeters >= 0.75f && eastMeters <= 3.25f) ? 2.0f : 0.0f;
                                const float cellDepthMeters = referenceDepthMeters + waveHeightOffsetMeters;
                                auto& cell = ridgeFluidStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                                cell.fluidDepthMeters = cellDepthMeters;
                                cell.bedrockElevationMeters = 0.0f;
                                cell.temperatureKelvin = temperatureKelvin;
                                cell.depthTemperatureProduct = cellDepthMeters * enthalpyKelvin;
                                cell.depthTemperatureProductLow = 0.0f;
                                cell.solidFraction = 0.0f;
                                cell.gpuMaterialIndex = materialSlot;
                                cell.thermodynamicMaterialIndex = materialSlot;
                                cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                            }
                        }
                    }
                    if (!waveEngine.uploadSurfaceStatesBlocking(ridgeFluidStates)) {
                        return false;
                    }
                    waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals = atmosphericPressurePascals;
                    waveWorld.cameraState.isWalkModeEnabled = true;
                    waveWorld.cameraState.surfaceYawRadians = 0.0f;
                    waveWorld.cameraState.surfacePitchRadians = 1.45f;

                    // 1. Fresh baseline probe at trough (E=0.00 m, Y=0.50 m above 0 m trough).
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.50f, 0.0f};
                    dispatchBlockingProbe(0.0);
                    double freshAboveTroughLuminance = 0.0;
                    std::uint32_t freshAboveTroughDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(freshAboveTroughLuminance, freshAboveTroughDarkPixels)) {
                        return false;
                    }

                    // 2. Delayed probe captured on +2.0 m ridge (E=1.25 m), then camera moved to E=0.00 m, Y=0.50 m.
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{1.25f, 2.50f, 0.0f};
                    dispatchBlockingProbe(0.0);
                    const float ridgeCenterHeightMeters = waveWorld.latestSurfaceProbeResult.footCenterSurfaceHeightMeters;
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.50f, 0.0f};
                    double delayedAboveTroughLuminance = 0.0;
                    std::uint32_t delayedAboveTroughDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(delayedAboveTroughLuminance, delayedAboveTroughDarkPixels)) {
                        return false;
                    }

                    // 3. Delayed probe captured in 0.0 m trough (E=0.00 m), then camera moved 2 cm below +2.0 m ridge.
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.50f, 0.0f};
                    dispatchBlockingProbe(0.0);
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{1.25f, ridgeCenterHeightMeters - 0.02f, 0.0f};
                    double delayedShallowSubmergedLuminance = 0.0;
                    std::uint32_t delayedShallowSubmergedDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(delayedShallowSubmergedLuminance, delayedShallowSubmergedDarkPixels)) {
                        return false;
                    }

                    // 4. Outside fine (+/-2 m) patch: real GPU Shift+Click teleport 3.15 m from E=2.75 m (+2 m ridge)
                    //    onto E=-0.40 m, Y=1.77 m (0 m lowland), rendered BEFORE any fresh probe readback.
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{-0.40f, 1.77f, 0.0f};
                    waveWorld.cameraState.surfacePitchRadians = 1.45f;
                    dispatchBlockingProbe(0.0);
                    double freshTeleportDestLuminance = 0.0;
                    std::uint32_t freshTeleportDestDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(freshTeleportDestLuminance, freshTeleportDestDarkPixels)) {
                        return false;
                    }

                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{2.75f, 3.77f, 0.0f};
                    const glm::vec3 aimVectorToLowland =
                        glm::normalize(glm::vec3{-0.40f, 0.0f, 0.0f} - waveWorld.cameraState.surfacePositionMeters);
                    waveWorld.cameraState.surfaceYawRadians =
                        std::atan2(aimVectorToLowland.x, -aimVectorToLowland.z);
                    waveWorld.cameraState.surfacePitchRadians = std::asin(std::clamp(aimVectorToLowland.y, -1.0f, 1.0f));
                    {
                        const camera::CameraRay teleportRay = camera::computeCameraRayFromNormalizedScreen(
                            waveWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
                        );
                        SDL_GPUCommandBuffer* probeCommandBuffer =
                            SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                        waveEngine.dispatchFrameSimulation(
                            probeCommandBuffer, waveWorld, 0.0, teleportRay.origin, teleportRay.directionUnit, false
                        );
                        SDL_GPUFence* probeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(probeCommandBuffer);
                        waveEngine.trackSubmittedFence(probeFence, false);
                        waveEngine.pollCompletedReadbacks(waveWorld, true);
                    }
                    const bool teleportedToLowland = player::teleportPlayerToCrosshairTarget(waveWorld);
                    waveWorld.cameraState.surfaceYawRadians = 0.0f;
                    waveWorld.cameraState.surfacePitchRadians = 1.45f;
                    double delayedTeleportDestLuminance = 0.0;
                    std::uint32_t delayedTeleportDestDarkPixels = 0U;
                    if (!teleportedToLowland ||
                        !renderAndMeasureSkyLuminance(delayedTeleportDestLuminance, delayedTeleportDestDarkPixels)) {
                        return false;
                    }

                    // 5. Opposite jump outside fine (+/-2 m) patch: fresh probe at E=-0.40 m (0 m lowland),
                    //    then move 3.15 m East to E=2.75 m, Y=ridgeH-0.02 m (2 cm below +2 m ridge) BEFORE fresh probe.
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{-0.40f, 1.77f, 0.0f};
                    dispatchBlockingProbe(0.0);
                    waveWorld.cameraState.surfacePositionMeters =
                        glm::vec3{2.75f, ridgeCenterHeightMeters - 0.02f, 0.0f};
                    double delayedOutsideIntoRidgeLuminance = 0.0;
                    std::uint32_t delayedOutsideIntoRidgeDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(
                            delayedOutsideIntoRidgeLuminance, delayedOutsideIntoRidgeDarkPixels
                        )) {
                        return false;
                    }

                    // 6. Real anchor reanchor (+4.0 m East, generation N -> N+1):
                    //    dispatchFrameSimulation shifts GPU surface VRAM on the command buffer WITHOUT polling
                    //    the new probe readback back to CPU, so latestSurfaceProbeResult remains stale from the
                    //    previous anchor while WorldRenderer::drawWorld renders the shifted world.
                    //    (a) ridge (E=1.25 m) -> +4.0 m East onto 0 m plain (Y=0.50 m): must match fresh sky;
                    //    (b) plain (E=-1.25 m) -> +4.0 m East into +2 m ridge (Y=ridgeH-0.02 m): must cover with void=0.
                    auto restoreRidgeWorldForReanchor = [&]() -> bool {
                        waveWorld.pendingGpuShiftEastMeters = 0.0;
                        waveWorld.pendingGpuShiftNorthMeters = 0.0;
                        return waveEngine.uploadSurfaceStatesBlocking(ridgeFluidStates);
                    };

                    // 6a: ridge -> +4 m East onto plain (stale ridge probe retained on CPU).
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{1.25f, 2.50f, 0.0f};
                    dispatchBlockingProbe(0.0);
                    const auto staleRidgeProbe = waveWorld.latestSurfaceProbeResult;
                    world::moveSurfaceCameraAndReanchor(waveWorld, 4.0f, 0.0f, 0.0f);
                    waveWorld.cameraState.surfacePositionMeters.y = 0.50f;
                    {
                        SDL_GPUCommandBuffer* shiftCommandBuffer =
                            SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                        waveEngine.dispatchFrameSimulation(
                            shiftCommandBuffer,
                            waveWorld,
                            0.0,
                            waveWorld.cameraState.surfacePositionMeters,
                            glm::vec3{0.0f, -1.0f, 0.0f},
                            false
                        );
                        SDL_GPUFence* shiftFence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
                        waveEngine.trackSubmittedFence(shiftFence, false);
                        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                    }
                    // Explicitly keep the stale pre-reanchor CPU probe (do not poll new probe readback yet).
                    waveWorld.latestSurfaceProbeResult = staleRidgeProbe;
                    double reanchorAbovePlainLuminance = 0.0;
                    std::uint32_t reanchorAbovePlainDarkPixels = 0U;
                    const bool reanchorAboveOk =
                        renderAndMeasureSkyLuminance(reanchorAbovePlainLuminance, reanchorAbovePlainDarkPixels);
                    waveEngine.pollCompletedReadbacks(waveWorld, true);

                    // 6b: plain -> +4 m East into +2 m ridge (-2 cm submerged, stale plain probe retained on CPU).
                    if (!restoreRidgeWorldForReanchor()) {
                        return false;
                    }
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{-1.25f, 0.50f, 0.0f};
                    dispatchBlockingProbe(0.0);
                    const auto stalePlainProbe = waveWorld.latestSurfaceProbeResult;
                    world::moveSurfaceCameraAndReanchor(waveWorld, 4.0f, 0.0f, 0.0f);
                    waveWorld.cameraState.surfacePositionMeters.y = ridgeCenterHeightMeters - 0.02f;
                    {
                        SDL_GPUCommandBuffer* shiftCommandBuffer =
                            SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                        waveEngine.dispatchFrameSimulation(
                            shiftCommandBuffer,
                            waveWorld,
                            0.0,
                            waveWorld.cameraState.surfacePositionMeters,
                            glm::vec3{0.0f, -1.0f, 0.0f},
                            false
                        );
                        SDL_GPUFence* shiftFence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
                        waveEngine.trackSubmittedFence(shiftFence, false);
                        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                    }
                    waveWorld.latestSurfaceProbeResult = stalePlainProbe;
                    double reanchorIntoRidgeLuminance = 0.0;
                    std::uint32_t reanchorIntoRidgeDarkPixels = 0U;
                    const bool reanchorIntoOk =
                        renderAndMeasureSkyLuminance(reanchorIntoRidgeLuminance, reanchorIntoRidgeDarkPixels);
                    waveEngine.pollCompletedReadbacks(waveWorld, true);
                    if (!reanchorAboveOk || !reanchorIntoOk) {
                        return false;
                    }

                    std::printf(
                        "[test-gpu] #127 review P2 delayed-probe & teleport/reanchor (%s): "
                        "ridgeH=%.2fm | inPatch fresh(%.3f/%u) vs delayed(%.3f/%u) intoRidge(-2cm)=%.3f/%u | "
                        "teleport3.15m fresh(%.3f/%u) vs preProbe(%.3f/%u) | outPatchIntoRidge(-2cm)=%.3f/%u | "
                        "reanchor4m plain=%.3f/%u intoRidge(-2cm)=%.3f/%u\n",
                        fluidLabel,
                        ridgeCenterHeightMeters,
                        freshAboveTroughLuminance,
                        freshAboveTroughDarkPixels,
                        delayedAboveTroughLuminance,
                        delayedAboveTroughDarkPixels,
                        delayedShallowSubmergedLuminance,
                        delayedShallowSubmergedDarkPixels,
                        freshTeleportDestLuminance,
                        freshTeleportDestDarkPixels,
                        delayedTeleportDestLuminance,
                        delayedTeleportDestDarkPixels,
                        delayedOutsideIntoRidgeLuminance,
                        delayedOutsideIntoRidgeDarkPixels,
                        reanchorAbovePlainLuminance,
                        reanchorAbovePlainDarkPixels,
                        reanchorIntoRidgeLuminance,
                        reanchorIntoRidgeDarkPixels
                    );
                    if (ridgeCenterHeightMeters < 1.85f ||
                        std::abs(delayedAboveTroughLuminance - freshAboveTroughLuminance) > 0.5 ||
                        delayedAboveTroughDarkPixels != freshAboveTroughDarkPixels ||
                        delayedShallowSubmergedDarkPixels > 0U ||
                        std::abs(delayedTeleportDestLuminance - freshTeleportDestLuminance) > 0.5 ||
                        delayedTeleportDestDarkPixels != freshTeleportDestDarkPixels ||
                        delayedOutsideIntoRidgeDarkPixels > 0U ||
                        std::abs(reanchorAbovePlainLuminance - freshTeleportDestLuminance) > 1.0 ||
                        reanchorAbovePlainDarkPixels != freshTeleportDestDarkPixels ||
                        reanchorIntoRidgeDarkPixels > 0U) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#127 review P2 delayed-probe/teleport/reanchor %s sky/submergence mismatch)\n",
                            fluidLabel
                        );
                        return false;
                    }
                    return true;
                };

                transitionOk =
                    verifyDelayedRidgeAndTroughTransition(
                        magmaMaterialSlot, 2250.0f, 2250.0f + 400000.0f / 1200.0f, 0.0, "magma"
                    ) &&
                    verifyDelayedRidgeAndTroughTransition(
                        waterMaterialSlot, 293.15f, 293.15f + 333500.0f / 4182.0f, 101325.0, "water"
                    );
                if (transitionOk) {
                    // #127 P2 review fix regression: on a deferred surface-shift frame (pendingGpuShiftEastMeters
                // or pendingGpuShiftNorthMeters != 0 before GPU VRAM shift commits), rendered terrain geometry,
                // frustum culling, CSM shadows, grain origin, and camera submergence optics must all share one
                // unified resident-buffer coordinate frame and match the post-commit render at zero sim step.
                const auto savedSurfaceAnchor = waveWorld.surfaceAnchor;
                const std::uint64_t savedAnchorGeneration = waveWorld.surfaceAnchorGeneration;
                const double savedAtmosphericPressurePascals =
                    waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals;
                std::vector<engine::gpu::GpuSurfaceCellState> savedSurfaceStatesForIsolation;
                transitionOk = waveEngine.downloadActiveSurfaceStates(savedSurfaceStatesForIsolation);

                auto verifyDeferredPendingShiftRenderConsistency = [&](bool testNorthAxis,
                                                                       bool testTranslucentWaterBasin,
                                                                       const char* caseLabel) -> bool {
                    waveWorld.pendingGpuShiftEastMeters = 0.0;
                    waveWorld.pendingGpuShiftNorthMeters = 0.0;
                    std::vector<engine::gpu::GpuSurfaceCellState> plateauStates(
                        engine::gpu::gpuSurfaceDomainCount * 512U * 512U
                    );
                    const float planetReferenceDepthMeters =
                        static_cast<float>(waveWorld.planetConfiguration.referenceFluidDepthMeters);
                    const float coldTemperatureKelvin = 293.15f;
                    const float coldEnthalpyKelvin = coldTemperatureKelvin + 333500.0f / 4182.0f;
                    const float hotTemperatureKelvin = 2250.0f;
                    const float hotEnthalpyKelvin = hotTemperatureKelvin + 400000.0f / 1200.0f;
                    const float plateauTemperatureKelvin =
                        testTranslucentWaterBasin ? coldTemperatureKelvin : hotTemperatureKelvin;
                    const float plateauEnthalpyKelvin =
                        testTranslucentWaterBasin ? coldEnthalpyKelvin : hotEnthalpyKelvin;
                    const float plateauMaterialSlot =
                        testTranslucentWaterBasin ? waterMaterialSlot : magmaMaterialSlot;
                    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                        const float referenceDepthMeters =
                            static_cast<float>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
                        const float spacingMeters =
                            static_cast<float>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
                        const float halfSpanMeters = 256.0f * spacingMeters;
                        const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                        for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
                            const float northMeters =
                                (static_cast<float>(northCell) + 0.5f) * spacingMeters - halfSpanMeters;
                            for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                                const float eastMeters =
                                    (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                                const float axisCoordinateMeters = testNorthAxis ? northMeters : eastMeters;
                                const bool isElevatedPlateau = (domainIndex == 0U && axisCoordinateMeters >= 2.0f);
                                const float cellDepthMeters = referenceDepthMeters + (isElevatedPlateau ? 8.0f : 0.0f);
                                const float cellTemperatureKelvin =
                                    isElevatedPlateau ? plateauTemperatureKelvin : coldTemperatureKelvin;
                                const float cellEnthalpyKelvin =
                                    isElevatedPlateau ? plateauEnthalpyKelvin : coldEnthalpyKelvin;
                                const float cellMaterialSlot =
                                    isElevatedPlateau ? plateauMaterialSlot : waterMaterialSlot;
                                auto& cell = plateauStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                                cell.fluidDepthMeters = cellDepthMeters;
                                cell.bedrockElevationMeters = 0.0f;
                                cell.temperatureKelvin = cellTemperatureKelvin;
                                cell.depthTemperatureProduct = cellDepthMeters * cellEnthalpyKelvin;
                                cell.depthTemperatureProductLow = 0.0f;
                                cell.solidFraction = 0.0f;
                                cell.gpuMaterialIndex = cellMaterialSlot;
                                cell.thermodynamicMaterialIndex = cellMaterialSlot;
                                cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                            }
                        }
                    }
                    if (!waveEngine.uploadSurfaceStatesBlocking(plateauStates)) {
                        return false;
                    }

                    waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals =
                        testTranslucentWaterBasin ? 101325.0 : 0.0;
                    waveWorld.cameraState.isWalkModeEnabled = true;
                    waveWorld.cameraState.surfaceYawRadians = 0.0f;
                    waveWorld.cameraState.surfacePitchRadians = -1.45f;
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 10.0f, 0.0f};

                    // Capture cold plain baseline at origin before the +4 m move so we verify the hot plateau
                    // really differs from the cold plain and cannot pass trivially.
                    double coldPlainBaselineLuminance = 0.0;
                    std::uint32_t coldPlainBaselineDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(coldPlainBaselineLuminance, coldPlainBaselineDarkPixels)) {
                        return false;
                    }

                    // Normal +4 m move along East (or North) triggers anchor reanchor and queues pendingGpuShift = +4 m,
                    // wrapping camera back to (0, 10, 0) BEFORE any GPU shift dispatch commits.
                    world::moveSurfaceCameraAndReanchor(
                        waveWorld, testNorthAxis ? 0.0f : 4.0f, testNorthAxis ? 4.0f : 0.0f, 0.0f
                    );
                    const double expectedPendingShift = testNorthAxis
                        ? waveWorld.pendingGpuShiftNorthMeters
                        : waveWorld.pendingGpuShiftEastMeters;
                    if (std::abs(expectedPendingShift - 4.0) > 1.0e-6 ||
                        std::abs(waveWorld.cameraState.surfacePositionMeters.x) > 1.0e-5f ||
                        std::abs(waveWorld.cameraState.surfacePositionMeters.z) > 1.0e-5f) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#127 P2 deferred shift %s setup): pending=%.3f cam=(%.3f,%.3f,%.3f)\n",
                            caseLabel,
                            expectedPendingShift,
                            waveWorld.cameraState.surfacePositionMeters.x,
                            waveWorld.cameraState.surfacePositionMeters.y,
                            waveWorld.cameraState.surfacePositionMeters.z
                        );
                        return false;
                    }

                    // 1. Render BEFORE GPU shift commits: above plateau looking straight down (pitch = -1.45 rad).
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 10.0f, 0.0f};
                    waveWorld.cameraState.surfacePitchRadians = -1.45f;
                    double pendingAboveLuminance = 0.0;
                    std::uint32_t pendingAboveDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(pendingAboveLuminance, pendingAboveDarkPixels)) {
                        return false;
                    }

                    // 2. Render BEFORE GPU shift commits: submerged 5 cm below +8 m plateau looking up (pitch = +1.45 rad).
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.95f, 0.0f};
                    waveWorld.cameraState.surfacePitchRadians = 1.45f;
                    double pendingSubmergedUpLuminance = 0.0;
                    std::uint32_t pendingSubmergedUpDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(pendingSubmergedUpLuminance, pendingSubmergedUpDarkPixels)) {
                        return false;
                    }

                    // 3. Render BEFORE GPU shift commits: submerged 50 cm below +8 m plateau looking across terrain.
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.50f, 0.0f};
                    waveWorld.cameraState.surfacePitchRadians = -0.35f;
                    double pendingSubmergedHorizontalLuminance = 0.0;
                    std::uint32_t pendingSubmergedHorizontalDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(
                            pendingSubmergedHorizontalLuminance, pendingSubmergedHorizontalDarkPixels
                        )) {
                        return false;
                    }

                    // Commit the exact pending GPU shift with zero simulation step.
                    {
                        SDL_GPUCommandBuffer* commitCommandBuffer =
                            SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                        waveEngine.dispatchFrameSimulation(
                            commitCommandBuffer,
                            waveWorld,
                            0.0,
                            glm::vec3{0.0f, 10.0f, 0.0f},
                            glm::vec3{0.0f, -1.0f, 0.0f},
                            false
                        );
                        SDL_GPUFence* commitFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commitCommandBuffer);
                        waveEngine.trackSubmittedFence(commitFence, false);
                        waveEngine.pollCompletedReadbacks(waveWorld, true);
                    }
                    if (std::abs(waveWorld.pendingGpuShiftEastMeters) > 1.0e-6 ||
                        std::abs(waveWorld.pendingGpuShiftNorthMeters) > 1.0e-6) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#127 P2 deferred shift %s commit did not clear pending shift)\n",
                            caseLabel
                        );
                        return false;
                    }

                    // 4. Render AFTER GPU shift commits at the EXACT same three poses.
                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 10.0f, 0.0f};
                    waveWorld.cameraState.surfacePitchRadians = -1.45f;
                    double committedAboveLuminance = 0.0;
                    std::uint32_t committedAboveDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(committedAboveLuminance, committedAboveDarkPixels)) {
                        return false;
                    }

                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.95f, 0.0f};
                    waveWorld.cameraState.surfacePitchRadians = 1.45f;
                    double committedSubmergedUpLuminance = 0.0;
                    std::uint32_t committedSubmergedUpDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(committedSubmergedUpLuminance, committedSubmergedUpDarkPixels)) {
                        return false;
                    }

                    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.50f, 0.0f};
                    waveWorld.cameraState.surfacePitchRadians = -0.35f;
                    double committedSubmergedHorizontalLuminance = 0.0;
                    std::uint32_t committedSubmergedHorizontalDarkPixels = 0U;
                    if (!renderAndMeasureSkyLuminance(
                            committedSubmergedHorizontalLuminance, committedSubmergedHorizontalDarkPixels
                        )) {
                        return false;
                    }

                    std::printf(
                        "[test-gpu] #127 P2 deferred-shift frame parity (%s +4m): "
                        "coldPlain=%.3f/%u | above pending=%.3f/%u vs committed=%.3f/%u | "
                        "submergedUp pending=%.3f/%u vs committed=%.3f/%u | "
                        "submergedHoriz pending=%.3f/%u vs committed=%.3f/%u\n",
                        caseLabel,
                        coldPlainBaselineLuminance,
                        coldPlainBaselineDarkPixels,
                        pendingAboveLuminance,
                        pendingAboveDarkPixels,
                        committedAboveLuminance,
                        committedAboveDarkPixels,
                        pendingSubmergedUpLuminance,
                        pendingSubmergedUpDarkPixels,
                        committedSubmergedUpLuminance,
                        committedSubmergedUpDarkPixels,
                        pendingSubmergedHorizontalLuminance,
                        pendingSubmergedHorizontalDarkPixels,
                        committedSubmergedHorizontalLuminance,
                        committedSubmergedHorizontalDarkPixels
                    );

                    const bool hotPlateauContrastOk =
                        testTranslucentWaterBasin || (committedAboveLuminance >= coldPlainBaselineLuminance + 30.0);
                    if (!hotPlateauContrastOk ||
                        pendingAboveDarkPixels > 0U ||
                        committedAboveDarkPixels > 0U ||
                        std::abs(pendingAboveLuminance - committedAboveLuminance) > 1.0 ||
                        pendingSubmergedUpDarkPixels > 0U ||
                        committedSubmergedUpDarkPixels > 0U ||
                        std::abs(pendingSubmergedUpLuminance - committedSubmergedUpLuminance) > 1.0 ||
                        pendingSubmergedHorizontalDarkPixels > 0U ||
                        committedSubmergedHorizontalDarkPixels > 0U ||
                        std::abs(pendingSubmergedHorizontalLuminance - committedSubmergedHorizontalLuminance) > 1.5) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#127 P2 deferred-shift %s render mismatch between pending and committed frames)\n",
                            caseLabel
                        );
                        return false;
                    }
                    return true;
                };

                if (transitionOk) {
                    transitionOk =
                        verifyDeferredPendingShiftRenderConsistency(false, false, "East-magma") &&
                        verifyDeferredPendingShiftRenderConsistency(true, false, "North-magma") &&
                        verifyDeferredPendingShiftRenderConsistency(false, true, "East-water");
                }

                // Restore world & GPU surface state cleanly so section 3h stays strictly isolated.
                waveWorld.pendingGpuShiftEastMeters = 0.0;
                waveWorld.pendingGpuShiftNorthMeters = 0.0;
                waveWorld.surfaceAnchor = savedSurfaceAnchor;
                waveWorld.surfaceAnchorGeneration = savedAnchorGeneration;
                waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals = savedAtmosphericPressurePascals;
                if (transitionOk && !savedSurfaceStatesForIsolation.empty()) {
                    transitionOk = waveEngine.uploadSurfaceStatesBlocking(savedSurfaceStatesForIsolation);
                }
                }
            }
            if (downloadBuffer != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
            if (depthTexture != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTexture);
            if (colorTexture != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTexture);
            transitionRenderer.shutdown();
            if (!transitionOk) {
                waveEngine.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #127 P2 Finding 2 sub-near-plane transition (2cm/5cm/15cm/1.5m @ pitch=1.45): magma+water void=0 (PASS)\n"
            );
        }

        // 3h. #127 P2 Finding 3 regression: unintentional 15 cm wave submersion without pressing C must NEVER
        //     turn plain W (pitch = -0.75 rad) into a dive command; camera must immediately recover above surface.
        {
            waveWorld.cameraState.isWalkModeEnabled = true;
            waveWorld.cameraState.surfaceYawRadians = 0.0f;
            waveWorld.cameraState.surfacePitchRadians = -0.75f;
            waveWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            waveWorld.playerLocomotion.isGrounded = false;
            waveWorld.playerLocomotion.isIntentionallySubmerged = false;
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 1.0f, 0.0f};
            dispatchBlockingProbe(0.0);
            const float surfaceMeters = waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, surfaceMeters - 0.15f, 0.0f};

            player::PlayerLocomotionCommand walkForwardLookingDown{};
            walkForwardLookingDown.forwardInput = 1.0f;
            player::stepPlayerLocomotion(waveWorld, walkForwardLookingDown, 1.0 / 60.0);
            const float recoveredEyeMeters = waveWorld.cameraState.surfacePositionMeters.y;
            const float recoveredVerticalVelocity = waveWorld.playerLocomotion.verticalVelocityMetersPerSecond;
            if (recoveredEyeMeters < surfaceMeters + 0.12f || recoveredVerticalVelocity < 0.0f ||
                waveWorld.playerLocomotion.isIntentionallySubmerged) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 P2 Finding 3 unintentional submerge + W): eye=%.4f m (surf=%.4f m) vy=%.4f sub=%d\n",
                    recoveredEyeMeters, surfaceMeters, recoveredVerticalVelocity,
                    waveWorld.playerLocomotion.isIntentionallySubmerged ? 1 : 0
                );
                waveEngine.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #127 P2 Finding 3 unintentional -15cm submerge + W(pitch=-0.75): eye=%.3f m (+%.3f m above surf) vy=%.2f (PASS)\n",
                recoveredEyeMeters, recoveredEyeMeters - surfaceMeters, recoveredVerticalVelocity
            );
        }

        waveEngine.shutdown();
    }

    return verifyShorelineLocomotion203(graphicsDevice) && verifyFineCollisionPatchAlignment(graphicsDevice);
}

} // namespace derivean::application::test
