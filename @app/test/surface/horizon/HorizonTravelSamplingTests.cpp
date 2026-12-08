// One travel route compares cached, live, and independently sampled surface cells along the same sequence of anchors (665 lines).
#include "surface/horizon/HorizonSeamChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <initializer_list>
#include <vector>

namespace derivean::application::test::surface::horizon {

bool verifySpatialPlanetSamplingOnTravel107(const render::device::GraphicsDevice& graphicsDevice) {
    // Part 1 (#107 review finding 2 + cell 39780 probe check): immediately at t=0 on seed 42,
    // verify bedrock == 0 m (never conflated with fluid elevation offset), spatially varying
    // thermalColumnDepthMeters matches exact Delaunay fluidDepthMeters across D3, and Walk/Fly crosshair hits work.
    {
        engine::world::SimulationWorldState initWorld = engine::world::createInitialSimulationWorld(42ULL);
        initWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(initWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationEngine initEngine;
        if (!initEngine.initialize(graphicsDevice, initWorld)) {
            initEngine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> initStates;
        if (!initEngine.downloadActiveSurfaceStates(initStates)) {
            initEngine.shutdown();
            return false;
        }

        auto samplePlanetAtLocalMeters = [&](const engine::world::SimulationWorldState& w, double eastM, double northM) {
            const double R = w.planetConfiguration.planetRadiusMeters;
            const double dist = std::hypot(eastM, northM);
            auto dir = w.surfaceAnchor.anchorDirection;
            if (dist > 1.0e-6) {
                const double theta = dist / R;
                const auto tangent = derivean::simulation::math::scaleVector(
                    derivean::simulation::math::addVectors(
                        derivean::simulation::math::scaleVector(w.surfaceAnchor.eastAxis, eastM),
                        derivean::simulation::math::scaleVector(w.surfaceAnchor.northAxis, northM)
                    ),
                    1.0 / dist
                );
                dir = derivean::simulation::math::normalizeVector(derivean::simulation::math::addVectors(
                    derivean::simulation::math::scaleVector(w.surfaceAnchor.anchorDirection, std::cos(theta)),
                    derivean::simulation::math::scaleVector(tangent, std::sin(theta))
                ));
            }
            return derivean::simulation::planet::samplePlanetContinuousAtDirection(
                w.planetGrid, w.planetConfiguration, w.currentPlanetState, dir
            );
        };

        const double d3Spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[3]);
        const double d3HalfSpan = 256.0 * d3Spacing;
        const auto& cell00 = initStates[flatSurfaceIndex(3U, 0U, 0U)];
        const auto& cell511 = initStates[flatSurfaceIndex(3U, 511U, 511U)];
        const auto planet00 = samplePlanetAtLocalMeters(initWorld, 0.5 * d3Spacing - d3HalfSpan, 0.5 * d3Spacing - d3HalfSpan);
        const auto planet511 = samplePlanetAtLocalMeters(initWorld, 511.5 * d3Spacing - d3HalfSpan, 511.5 * d3Spacing - d3HalfSpan);

        const double bedrockErr00 = std::abs(static_cast<double>(cell00.bedrockElevationMeters) - planet00.bedrockElevationMeters);
        const double bedrockErr511 = std::abs(static_cast<double>(cell511.bedrockElevationMeters) - planet511.bedrockElevationMeters);
        const double depthErr00 = std::abs(static_cast<double>(cell00.thermalColumnDepthMeters) - planet00.fluidDepthMeters);
        const double depthErr511 = std::abs(static_cast<double>(cell511.thermalColumnDepthMeters) - planet511.fluidDepthMeters);
        if (bedrockErr00 > 1.0e-4 || bedrockErr511 > 1.0e-4 || depthErr00 > 0.05 || depthErr511 > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 bedrock/thermal separation): D3(0,0) bed=%.5f(exp %.5f) H=%.5f(exp %.5f) | D3(511,511) bed=%.5f(exp %.5f) H=%.5f(exp %.5f)\n",
                cell00.bedrockElevationMeters, planet00.bedrockElevationMeters,
                cell00.thermalColumnDepthMeters, planet00.fluidDepthMeters,
                cell511.bedrockElevationMeters, planet511.bedrockElevationMeters,
                cell511.thermalColumnDepthMeters, planet511.fluidDepthMeters
            );
            initEngine.shutdown();
            return false;
        }

        // Verify landing at cell 39780 (lat +28.12, lon +41.81) produces a valid GPU Walk probe hit AND
        // valid analytic 1:1 horizon fallback hit when aiming past D3 from 5 km Fly altitude.
        const auto target39780 = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(28.12, 41.81);
        engine::world::landAtPlanetDirection(initWorld, target39780);
        initEngine.preparePendingSurfaceTransition(initWorld);
        {
            const auto ray = engine::camera::computeCameraRayFromNormalizedScreen(
                initWorld.cameraState, engine::camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
            );
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            initEngine.dispatchFrameSimulation(cmd, initWorld, 1.0 / 60.0, ray.origin, ray.directionUnit, false);
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            initEngine.trackSubmittedFence(fence, false);
            initEngine.pollCompletedReadbacks(initWorld, true);
        }
        const auto walkProbe = initEngine.latestProbeResult();
        initWorld.cameraState.isWalkModeEnabled = false;
        initWorld.cameraState.surfacePositionMeters.y = 5000.0f;
        initWorld.cameraState.surfacePitchRadians = -0.14f;
        engine::gpu::GpuSurfaceProbeResult missProbe{};
        const auto flyReport = engine::world::buildFrameDiagnosticReport(
            initWorld, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0
        );
        const double flyHorizonMaxCoord = std::max(
            std::abs(flyReport.inspectedVoxelColumn.localEastMeters),
            std::abs(flyReport.inspectedVoxelColumn.localNorthMeters)
        );

        // #107 follow-up P2 regression 1: seed 42 normal start standing over a depression below reference
        // planet radius, switch to Fly, look UP into the sky at +0.5 rad and +0.1 rad.
        // GPU probe misses (hit=0) and analytic horizon fallback MUST report hasValidHit == false (no sky hit!).
        engine::world::SimulationWorldState skyWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(skyWorld, engine::camera::ViewMode::SurfaceVoxels);
        const auto startSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            skyWorld.planetGrid, skyWorld.planetConfiguration, skyWorld.currentPlanetState,
            skyWorld.surfaceAnchor.anchorDirection
        );
        skyWorld.cameraState.isWalkModeEnabled = false;
        skyWorld.cameraState.surfacePositionMeters = glm::vec3{
            0.0f,
            static_cast<float>(startSample.surfaceElevationOffsetMeters) + 1.85f,
            0.0f,
        };
        skyWorld.cameraState.surfaceYawRadians = 0.0f;
        skyWorld.cameraState.surfacePitchRadians = 0.5f;
        const auto skyReport05 = engine::world::buildFrameDiagnosticReport(
            skyWorld, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0
        );
        skyWorld.cameraState.surfacePitchRadians = 0.1f;
        const auto skyReport01 = engine::world::buildFrameDiagnosticReport(
            skyWorld, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0
        );
        initEngine.shutdown();

        if (walkProbe.hitFoundFlag < 0.5f ||
            !flyReport.inspectedVoxelColumn.hasValidHit ||
            flyHorizonMaxCoord < 16300.0 ||
            skyReport05.inspectedVoxelColumn.hasValidHit ||
            skyReport01.inspectedVoxelColumn.hasValidHit) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 probe / sky fallback): walkHit=%.1f flyHorizonHit=%d (maxCoord=%.1f m) | sky+0.5hit=%d sky+0.1hit=%d\n",
                walkProbe.hitFoundFlag,
                flyReport.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                flyHorizonMaxCoord,
                skyReport05.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                skyReport01.inspectedVoxelColumn.hasValidHit ? 1 : 0
            );
            return false;
        }
        std::printf(
            "[test-gpu] #107 bedrock/thermal & probe: D3(0,0) bed=%.3f H=%.2f(exp %.2f) D3(511,511) H=%.2f(exp %.2f) | cell39780 walkHit=%.1f flyHorizonHit=1 (E=%.1f km N=%.1f km T=%.1f K) | sky(+0.5,+0.1)=0/0\n",
            cell00.bedrockElevationMeters, cell00.thermalColumnDepthMeters, planet00.fluidDepthMeters,
            cell511.thermalColumnDepthMeters, planet511.fluidDepthMeters,
            walkProbe.hitFoundFlag,
            flyReport.inspectedVoxelColumn.localEastMeters * 1.0e-3,
            flyReport.inspectedVoxelColumn.localNorthMeters * 1.0e-3,
            flyReport.inspectedVoxelColumn.temperatureKelvin
        );
    }

    // Part 1b (#107 follow-up P2 regression 2): High-speed 25 km/s Fly at 60 Hz with paused planetary time
    // across 120 and 240 frames (50 km and 100 km) via production moveSurfaceCameraAndReanchor must keep
    // retained shift-history + vertex-snapshot memory strictly O(1) bounded (< 64 KiB, not ~1 GiB/h)
    // AND reconstruct bit-identically after LRU cache eviction!
    {
        engine::world::SimulationWorldState flyWorld = engine::world::createInitialSimulationWorld(42ULL);
        flyWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::SurfaceVoxels);
        flyWorld.cameraState.isWalkModeEnabled = false;
        flyWorld.cameraState.surfacePositionMeters.y = 5000.0f;

        render::simulation::GpuSimulationEngine flyEngine;
        if (!flyEngine.initialize(graphicsDevice, flyWorld)) {
            flyEngine.shutdown();
            return false;
        }

        const float stepMetersPerFrame = 25000.0f / 60.0f; // 25 km/s @ 60 Hz = 416.67 m/frame
        std::size_t bytesAfter120 = 0U;
        std::size_t shiftsAfter120 = 0U;
        for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
            engine::world::moveSurfaceCameraAndReanchor(
                flyWorld, stepMetersPerFrame, 0.0f, 0.0f
            );
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            flyEngine.dispatchFrameSimulation(
                commandBuffer, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            flyEngine.trackSubmittedFence(fence, false, &flyWorld);
            if (fence == nullptr) {
                return false;
            }
            if (frameIndex == 119) {
                bytesAfter120 = flyEngine.retainedShiftHistoryBytes();
                shiftsAfter120 = flyEngine.activeRegionShiftCount();
            }
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const std::size_t bytesAfter240 = flyEngine.retainedShiftHistoryBytes();
        const std::size_t shiftsAfter240 = flyEngine.activeRegionShiftCount();
        const auto flownEndpointDirection = flyWorld.surfaceAnchor.anchorDirection;
        std::vector<engine::gpu::GpuSurfaceCellState> expectedFlownStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> expectedFlownLedger{};
        if (!flyEngine.downloadActiveSurfaceStates(expectedFlownStates) ||
            !flyEngine.downloadSurfaceBoundaryLedger(expectedFlownLedger)) {
            flyEngine.shutdown();
            return false;
        }

        // Evict flown site from the 4-slot RAM LRU cache by visiting 5 distant antipodal sites.
        const derivean::simulation::math::Vector3Double distantSites[5] = {
            derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
            derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
        };
        for (const auto& siteDir : distantSites) {
            engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(flyWorld, siteDir);
            flyEngine.preparePendingSurfaceTransition(flyWorld);
        }

        // Return to evicted flown endpoint and drain budgeted replay to completion.
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(flyWorld, flownEndpointDirection);
        flyEngine.preparePendingSurfaceTransition(flyWorld);
        int replaySafetyFrames = 0;
        while (flyEngine.isSurfaceTransitionInProgress() && replaySafetyFrames < 100) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            flyEngine.dispatchFrameSimulation(
                cmd, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            flyEngine.trackSubmittedFence(fence, false);
            replaySafetyFrames += 1;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuSurfaceCellState> replayedFlownStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> replayedFlownLedger{};
        const bool downloadedReplayed =
            flyEngine.downloadActiveSurfaceStates(replayedFlownStates) &&
            flyEngine.downloadSurfaceBoundaryLedger(replayedFlownLedger);
        const bool stillInProgress = flyEngine.isSurfaceTransitionInProgress();
        flyEngine.shutdown();

        const bool replayExactMatch =
            downloadedReplayed &&
            !stillInProgress &&
            replayedFlownStates.size() == expectedFlownStates.size() &&
            std::memcmp(
                expectedFlownStates.data(),
                replayedFlownStates.data(),
                expectedFlownStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
            ) == 0;
        const bool ledgerExactMatch =
            downloadedReplayed &&
            std::memcmp(
                expectedFlownLedger.data(),
                replayedFlownLedger.data(),
                expectedFlownLedger.size() * sizeof(render::simulation::SurfaceDomainLedgerEntry)
            ) == 0;
        if (bytesAfter120 >= 65536U || bytesAfter240 >= 65536U || !replayExactMatch || !ledgerExactMatch) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 25 km/s Fly shift-history bound/replay): 120f=(%zu B, %zu shifts) 240f=(%zu B, %zu shifts) exactReplay=%d exactLedger=%d (D3 events %.0f vs %.0f)\n",
                bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240,
                replayExactMatch ? 1 : 0, ledgerExactMatch ? 1 : 0,
                replayedFlownLedger[3].accountingEventCount, expectedFlownLedger[3].accountingEventCount
            );
            return false;
        }
        std::printf(
            "[test-gpu] #107 25 km/s Fly history bound & evicted replay: 120f=(%zu B, %zu shifts) | 240f=(%zu B, %zu shifts) | evictedReplayBitExact=1 | ledgerBitExact=1 (D3 events=%.0f)\n",
            bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240, replayedFlownLedger[3].accountingEventCount
        );
    }

    // Part 1c (#107 P2 review repro): Run 1 production Metal live step (1/60 s, completedStepCount == 1)
    // after landing on seed 42, THEN pause and fly straight East at 25 km/s (60 Hz) for 120 and 240 frames.
    // Compaction MUST still trigger across the same-eventIndex suffix (tailEventIndex > creationEventIndex),
    // keeping retained shift-history bytes < 64 KiB at both 120f and 240f with bit-exact evicted replay!
    {
        engine::world::SimulationWorldState flyWorld = engine::world::createInitialSimulationWorld(42ULL);
        flyWorld.isSimulationPaused = false;
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::SurfaceVoxels);
        flyWorld.cameraState.isWalkModeEnabled = false;
        flyWorld.cameraState.surfacePositionMeters.y = 5000.0f;

        render::simulation::GpuSimulationEngine flyEngine;
        if (!flyEngine.initialize(graphicsDevice, flyWorld)) {
            flyEngine.shutdown();
            return false;
        }

        // Execute exactly 1 production Metal live step (1/60 s) before pausing.
        stepEngineDesktopOrder(graphicsDevice, flyEngine, flyWorld, 1.0 / 60.0);
        if (flyWorld.completedSimulationSteps != 1ULL) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 post-step Fly): expected completedSimulationSteps==1, got %llu\n",
                static_cast<unsigned long long>(flyWorld.completedSimulationSteps)
            );
            flyEngine.shutdown();
            return false;
        }
        flyWorld.isSimulationPaused = true;

        const float stepMetersPerFrame = 25000.0f / 60.0f; // 25 km/s @ 60 Hz = 416.67 m/frame
        std::size_t bytesAfter120 = 0U;
        std::size_t shiftsAfter120 = 0U;
        for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
            engine::world::moveSurfaceCameraAndReanchor(
                flyWorld, stepMetersPerFrame, 0.0f, 0.0f
            );
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            flyEngine.dispatchFrameSimulation(
                commandBuffer, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            flyEngine.trackSubmittedFence(fence, false, &flyWorld);
            if (fence == nullptr) {
                return false;
            }
            if (frameIndex == 119) {
                bytesAfter120 = flyEngine.retainedShiftHistoryBytes();
                shiftsAfter120 = flyEngine.activeRegionShiftCount();
            }
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const std::size_t bytesAfter240 = flyEngine.retainedShiftHistoryBytes();
        const std::size_t shiftsAfter240 = flyEngine.activeRegionShiftCount();
        const auto flownEndpointDirection = flyWorld.surfaceAnchor.anchorDirection;
        std::vector<engine::gpu::GpuSurfaceCellState> expectedFlownStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> expectedFlownLedger{};
        if (!flyEngine.downloadActiveSurfaceStates(expectedFlownStates) ||
            !flyEngine.downloadSurfaceBoundaryLedger(expectedFlownLedger)) {
            flyEngine.shutdown();
            return false;
        }

        // Evict flown site from the 4-slot RAM LRU cache by visiting 5 distant antipodal sites.
        const derivean::simulation::math::Vector3Double distantSites[5] = {
            derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
            derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
            derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
        };
        for (const auto& siteDir : distantSites) {
            engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(flyWorld, siteDir);
            flyEngine.preparePendingSurfaceTransition(flyWorld);
        }

        // Return to evicted flown endpoint and drain budgeted replay to completion.
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(flyWorld, flownEndpointDirection);
        flyEngine.preparePendingSurfaceTransition(flyWorld);
        int replaySafetyFrames = 0;
        while (flyEngine.isSurfaceTransitionInProgress() && replaySafetyFrames < 100) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            flyEngine.dispatchFrameSimulation(
                cmd, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            flyEngine.trackSubmittedFence(fence, false);
            replaySafetyFrames += 1;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuSurfaceCellState> replayedFlownStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> replayedFlownLedger{};
        const bool downloadedReplayed =
            flyEngine.downloadActiveSurfaceStates(replayedFlownStates) &&
            flyEngine.downloadSurfaceBoundaryLedger(replayedFlownLedger);
        const bool stillInProgress = flyEngine.isSurfaceTransitionInProgress();
        flyEngine.shutdown();

        const bool replayExactMatch =
            downloadedReplayed &&
            !stillInProgress &&
            replayedFlownStates.size() == expectedFlownStates.size() &&
            std::memcmp(
                expectedFlownStates.data(),
                replayedFlownStates.data(),
                expectedFlownStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
            ) == 0;
        const bool ledgerExactMatch =
            downloadedReplayed &&
            std::memcmp(
                expectedFlownLedger.data(),
                replayedFlownLedger.data(),
                expectedFlownLedger.size() * sizeof(render::simulation::SurfaceDomainLedgerEntry)
            ) == 0;
        if (flyWorld.currentPlanetState.completedStepCount != 1ULL ||
            bytesAfter120 >= 65536U ||
            bytesAfter240 >= 65536U ||
            shiftsAfter120 >= 120U ||
            shiftsAfter240 >= 120U ||
            !replayExactMatch ||
            !ledgerExactMatch) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 post-step 25 km/s Fly history bound/replay): planetSteps=%llu 120f=(%zu B, %zu shifts) 240f=(%zu B, %zu shifts) exactReplay=%d exactLedger=%d (D3 events %.0f vs %.0f, H %.6e vs %.6e, rad %.3f vs %.3f)\n",
                static_cast<unsigned long long>(flyWorld.currentPlanetState.completedStepCount),
                bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240,
                replayExactMatch ? 1 : 0, ledgerExactMatch ? 1 : 0,
                replayedFlownLedger[3].accountingEventCount, expectedFlownLedger[3].accountingEventCount,
                readSurfaceBoundaryEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
                readSurfaceBoundaryEnthalpyKelvinCubicMeters(expectedFlownLedger[3]),
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(expectedFlownLedger[3])
            );
            return false;
        }
        std::printf(
            "[test-gpu] #107 post-step (1 step -> pause) 25 km/s Fly history bound & evicted replay: 120f=(%zu B, %zu shifts) | 240f=(%zu B, %zu shifts) | evictedReplayBitExact=1 | ledgerBitExact=1 (D3 events=%.0f, H=%.6e, rad=%.3f)\n",
            bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240,
            replayedFlownLedger[3].accountingEventCount,
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(replayedFlownLedger[3])
        );
    }

    // Part 2 (#107 review finding 1 exact repro): +100y GPU Time-Warp on seed 42, disable sub-grid thermal
    // anomaly, keep physics dt=0, land at cold crust cell adjacent to an emergent hotspot, fly 48 km & 100 km
    // in 4 km increments across real Delaunay edges, and verify exact T, enthalpy, phase, bedrock & thermal depth
    // against CPU samplePlanetContinuousAtDirection at the exact same physical coordinates (including remainders).
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        engine.shutdown();
        return false;
    }

    constexpr double kHundredYearsSeconds = 100.0 * 365.25 * 86400.0;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchRadiativeTimeJump(cmd, world, kHundredYearsSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }

    // Disable random sub-grid thermal wave anomaly so GPU surface states must match the authoritative
    // continuous Delaunay planetary field cell-for-cell at landing and after arbitrary shifts.
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;

    std::uint32_t coldCellIndex = UINT32_MAX;
    std::uint32_t hotCellIndex = UINT32_MAX;
    double bestTempContrast = 0.0;
    for (std::uint32_t cell = 0U; cell < world.planetGrid.totalCellCount; ++cell) {
        const double hotTemp = world.currentPlanetState.temperatureKelvin[cell];
        if (hotTemp < 1350.0) {
            continue;
        }
        const std::uint8_t deg = world.planetGrid.cellPolygonVertexCounts[cell];
        for (std::uint8_t e = 0U; e < deg; ++e) {
            const auto& edge = world.planetGrid.edges[world.planetGrid.cellIncidentEdgeIndices[cell][e]];
            const std::uint32_t neighbor = (edge.firstCellIndex == cell) ? edge.secondCellIndex : edge.firstCellIndex;
            const double coldTemp = world.currentPlanetState.temperatureKelvin[neighbor];
            const double contrast = hotTemp - coldTemp;
            if (coldTemp < 600.0 && contrast > bestTempContrast) {
                bestTempContrast = contrast;
                hotCellIndex = cell;
                coldCellIndex = neighbor;
            }
        }
    }
    if (coldCellIndex == UINT32_MAX || hotCellIndex == UINT32_MAX) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 spatial travel): could not locate emergent hotspot-cold pair\n");
        engine.shutdown();
        return false;
    }

    const auto& coldDir = world.planetGrid.cellDirections[coldCellIndex];
    const auto& hotDir = world.planetGrid.cellDirections[hotCellIndex];
    engine::world::landAtPlanetDirection(world, coldDir);
    engine.preparePendingSurfaceTransition(world);
    if (world.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 spatial travel): landing did not complete\n");
        engine.shutdown();
        return false;
    }

    auto evaluateExactSurfaceErrors = [&](double& outMaxD3TempErr, double& outMaxD0TempErr,
                                          std::uint32_t& outPhaseMismatchCount, double& outMaxDepthErr) -> bool {
        std::vector<engine::gpu::GpuSurfaceCellState> states;
        if (!engine.downloadActiveSurfaceStates(states)) {
            return false;
        }
        const glm::vec4 remEast = engine.domainShiftRemainderEastMeters();
        const glm::vec4 remNorth = engine.domainShiftRemainderNorthMeters();
        const double R = world.planetConfiguration.planetRadiusMeters;

        outMaxD3TempErr = 0.0;
        outMaxD0TempErr = 0.0;
        outPhaseMismatchCount = 0U;
        outMaxDepthErr = 0.0;

        auto checkDomain = [&](std::uint32_t domainIndex, std::uint32_t stride, double& maxTempErrOut) {
            const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double halfSpan = 256.0 * dx;
            const double remE = static_cast<double>(remEast[static_cast<int>(domainIndex)]);
            const double remN = static_cast<double>(remNorth[static_cast<int>(domainIndex)]);
            for (std::uint32_t n = 0U; n < 512U; n += stride) {
                const double northM = (static_cast<double>(n) + 0.5) * dx - halfSpan - remN;
                for (std::uint32_t e = 0U; e < 512U; e += stride) {
                    const double eastM = (static_cast<double>(e) + 0.5) * dx - halfSpan - remE;
                    const double dist = std::hypot(eastM, northM);
                    auto dir = world.surfaceAnchor.anchorDirection;
                    if (dist > 1.0e-6) {
                        const double theta = dist / R;
                        const auto tangent = derivean::simulation::math::scaleVector(
                            derivean::simulation::math::addVectors(
                                derivean::simulation::math::scaleVector(world.surfaceAnchor.eastAxis, eastM),
                                derivean::simulation::math::scaleVector(world.surfaceAnchor.northAxis, northM)
                            ),
                            1.0 / dist
                        );
                        dir = derivean::simulation::math::normalizeVector(derivean::simulation::math::addVectors(
                            derivean::simulation::math::scaleVector(world.surfaceAnchor.anchorDirection, std::cos(theta)),
                            derivean::simulation::math::scaleVector(tangent, std::sin(theta))
                        ));
                    }
                    const auto expected = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                        world.planetGrid, world.planetConfiguration, world.currentPlanetState, dir
                    );
                    const auto& cell = states[flatSurfaceIndex(domainIndex, e, n)];
                    const double tempErr = std::abs(static_cast<double>(cell.temperatureKelvin) - expected.temperatureKelvin);
                    const double depthErr = std::abs(static_cast<double>(cell.thermalColumnDepthMeters) - expected.fluidDepthMeters);
                    maxTempErrOut = std::max(maxTempErrOut, tempErr);
                    outMaxDepthErr = std::max(outMaxDepthErr, depthErr);
                    const bool gpuFullySolid = (cell.solidFraction >= 0.999f);
                    const bool expPartiallyMolten = (expected.solidFraction < 0.99);
                    if (domainIndex == 3U && gpuFullySolid && expPartiallyMolten) {
                        ++outPhaseMismatchCount;
                    }
                }
            }
        };

        checkDomain(3U, 4U, outMaxD3TempErr); // 128x128 = 16,384 samples across D3
        checkDomain(0U, 16U, outMaxD0TempErr);
        return true;
    };

    double initD3TempErr = 0.0, initD0TempErr = 0.0, initDepthErr = 0.0;
    std::uint32_t initPhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(initD3TempErr, initD0TempErr, initPhaseMismatch, initDepthErr)) {
        engine.shutdown();
        return false;
    }

    auto flySteps = [&](int stepCount) {
        for (int step = 0; step < stepCount; ++step) {
            const double projE = derivean::simulation::math::computeDotProduct(hotDir, world.surfaceAnchor.eastAxis);
            const double projN = derivean::simulation::math::computeDotProduct(hotDir, world.surfaceAnchor.northAxis);
            const double horizNorm = std::hypot(projE, projN);
            if (horizNorm < 1.0e-6) {
                break;
            }
            const float stepEast = static_cast<float>(4000.0 * projE / horizNorm);
            const float stepNorth = static_cast<float>(4000.0 * projN / horizNorm);
            engine::world::moveSurfaceCameraAndReanchor(world, stepEast, stepNorth, 0.0f);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            engine.dispatchFrameSimulation(
                cmd, world, 0.0, glm::vec3{0.0f, 200.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
    };

    flySteps(12); // +48 km across Delaunay edges
    double travel48D3Err = 0.0, travel48D0Err = 0.0, travel48DepthErr = 0.0;
    std::uint32_t travel48PhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(travel48D3Err, travel48D0Err, travel48PhaseMismatch, travel48DepthErr)) {
        engine.shutdown();
        return false;
    }

    flySteps(13); // +100 km total directly into the molten hotspot
    double travel100D3Err = 0.0, travel100D0Err = 0.0, travel100DepthErr = 0.0;
    std::uint32_t travel100PhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(travel100D3Err, travel100D0Err, travel100PhaseMismatch, travel100DepthErr)) {
        engine.shutdown();
        return false;
    }
    engine.shutdown();

    const bool passLanding = (initD3TempErr < 0.05) && (initD0TempErr < 0.05) && (initPhaseMismatch == 0U) && (initDepthErr < 0.05);
    const bool pass48km = (travel48D3Err < 0.15) && (travel48D0Err < 1.0) && (travel48PhaseMismatch == 0U) && (travel48DepthErr < 0.1);
    const bool pass100km = (travel100D3Err < 0.15) && (travel100D0Err < 1.0) && (travel100PhaseMismatch == 0U) && (travel100DepthErr < 0.1);
    if (!passLanding || !pass48km || !pass100km) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 exact Delaunay travel): init(d3=%.3fK d0=%.3fK phase=%u H=%.3fm) | +48km(d3=%.3fK d0=%.3fK phase=%u H=%.3fm) | +100km(d3=%.3fK d0=%.3fK phase=%u H=%.3fm)\n",
            initD3TempErr, initD0TempErr, initPhaseMismatch, initDepthErr,
            travel48D3Err, travel48D0Err, travel48PhaseMismatch, travel48DepthErr,
            travel100D3Err, travel100D0Err, travel100PhaseMismatch, travel100DepthErr
        );
        return false;
    }

    std::printf(
        "[test-gpu] #107 exact Delaunay travel (cell %u -> %u): init(D3=%.4fK D0=%.4fK) | +48km(D3=%.4fK D0=%.4fK phaseErr=%u) | +100km(D3=%.4fK D0=%.4fK phaseErr=%u)\n",
        coldCellIndex, hotCellIndex,
        initD3TempErr, initD0TempErr,
        travel48D3Err, travel48D0Err, travel48PhaseMismatch,
        travel100D3Err, travel100D0Err, travel100PhaseMismatch
    );
    return true;
}

} // namespace derivean::application::test::surface::horizon
