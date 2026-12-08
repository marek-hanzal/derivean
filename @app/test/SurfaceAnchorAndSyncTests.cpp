// Cohesive GPU contract tests for #81 (replay-owned historical anchor), #87 (epoch-synced reanchor), #91 (same-frame reset+warp), #120 (derived probe/horizon/flight limits), #138 (East-positive longitude parity), and #159 (horizon flow sampling) (1780 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"
#include "LongitudeSignContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "player/locomotion/fn/ComputeSafeUnprobedFlightFeetElevation.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "camera/type/CameraRay.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::application::test {

namespace {

bool verifyMidReplayRedirectHistoricalAnchor81(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    auto buildWaterWorld = []() {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(42ULL);
        w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        w.planetConfiguration.referenceFluidDepthMeters = 50.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 278.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
        w.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds =
            w.planetConfiguration.astronomyConfiguration.solarMainSequenceAgeSeconds;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        const auto siteA = sphere::computeDirectionFromGeographicDegrees(45.0, 0.0);
        w.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(w.planetGrid, siteA);
        return w;
    };

    const double yearSec = 365.25 * 86400.0;
    engine::world::SimulationWorldState refWorld = buildWaterWorld();
    engine::world::SimulationWorldState redirWorld = buildWaterWorld();

    const auto siteADir = refWorld.surfaceAnchor.anchorDirection;
    const auto siteBDir = math::scaleVector(siteADir, -1.0);
    const auto siteCAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
        refWorld.planetGrid, refWorld.surfaceAnchor, 0.0, 11000.0
    );
    const auto siteCDir = siteCAnchor.anchorDirection;

    render::simulation::GpuSimulationEngine refEngine, redirEngine;
    if (!refEngine.initialize(graphicsDevice, refWorld) || !redirEngine.initialize(graphicsDevice, redirWorld)) {
        refEngine.shutdown();
        redirEngine.shutdown();
        return false;
    }

    // Reference: 12 frames of 16 ms at A, pause, +10y jump, then land 11 km north at C.
    for (int f = 0; f < 12; ++f) {
        const double dt = engine::world::consumeFrameSimulationDeltaSeconds(refWorld, 0.016);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        refEngine.dispatchFrameSimulation(cmd, refWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    refWorld.isSimulationPaused = true;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        refWorld.pendingRadiativeTimeJumpSeconds = 10.0 * yearSec;
        refEngine.dispatchFrameSimulation(cmd, refWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    engine::world::switchActiveViewMode(refWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(refWorld, siteCDir);
    refEngine.preparePendingSurfaceTransition(refWorld);

    // Redirect run: land at antipode B before the same 12 frames & +10y jump, return to A (replay active),
    // run 1 catch-up frame, redirect to C while replay is active, and let replay complete while paused.
    engine::world::switchActiveViewMode(redirWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(redirWorld, siteBDir);
    redirEngine.preparePendingSurfaceTransition(redirWorld);
    for (int f = 0; f < 12; ++f) {
        const double dt = engine::world::consumeFrameSimulationDeltaSeconds(redirWorld, 0.016);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        redirEngine.dispatchFrameSimulation(cmd, redirWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    redirWorld.isSimulationPaused = true;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        redirWorld.pendingRadiativeTimeJumpSeconds = 10.0 * yearSec;
        redirEngine.dispatchFrameSimulation(cmd, redirWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    engine::world::switchActiveViewMode(redirWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(redirWorld, siteADir);
    redirEngine.preparePendingSurfaceTransition(redirWorld);
    if (!redirEngine.isSurfaceTransitionInProgress()) {
        refEngine.shutdown();
        redirEngine.shutdown();
        std::fprintf(stderr, "[test-gpu] FAILED (#81 setup): expected multi-frame replay after +10y detour\n");
        return false;
    }

    // Run 1 catch-up frame, then redirect to C mid-replay.
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        redirEngine.dispatchFrameSimulation(cmd, redirWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        if (fence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        }
        redirEngine.trackSubmittedFence(fence, false);
    }
    engine::world::landAtPlanetDirection(redirWorld, siteCDir);
    redirEngine.preparePendingSurfaceTransition(redirWorld);

    int guard = 0;
    while (redirEngine.isSurfaceTransitionInProgress() && guard < 200) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        redirEngine.dispatchFrameSimulation(cmd, redirWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        redirEngine.trackSubmittedFence(fence, false);
        ++guard;
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    std::vector<engine::gpu::GpuSurfaceCellState> refStates, redirStates;
    const bool ok =
        refEngine.downloadActiveSurfaceStates(refStates) &&
        redirEngine.downloadActiveSurfaceStates(redirStates);
    refEngine.shutdown();
    redirEngine.shutdown();
    if (!ok || redirEngine.isSurfaceTransitionInProgress()) {
        return false;
    }

    double maxThetaDiff = 0.0;
    for (std::size_t i = 0U; i < refStates.size(); ++i) {
        const double refTheta =
            (static_cast<double>(refStates[i].depthTemperatureProduct) + static_cast<double>(refStates[i].depthTemperatureProductLow)) /
            std::max(static_cast<double>(refStates[i].fluidDepthMeters), 1.0e-3);
        const double redirTheta =
            (static_cast<double>(redirStates[i].depthTemperatureProduct) + static_cast<double>(redirStates[i].depthTemperatureProductLow)) /
            std::max(static_cast<double>(redirStates[i].fluidDepthMeters), 1.0e-3);
        maxThetaDiff = std::max(maxThetaDiff, std::abs(refTheta - redirTheta));
    }
    if (maxThetaDiff > 1.0e-4) {
        std::fprintf(stderr, "[test-gpu] FAILED (#81 mid-replay redirect anchor): maxThetaDiff=%.6f K\n", maxThetaDiff);
        return false;
    }
    return true;
}

bool verifyWalkingReanchorSyncsPostJumpPlanet87(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    world.currentPlanetState = world.initialPlanetState;
    world.isSimulationPaused = true;

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }

    // 1. Move east in 7 x 4 m reanchors; request ordinary async planet readback on the last frame at t = 0.
    for (int step = 0; step < 7; ++step) {
        engine::world::moveSurfaceCameraAndReanchor(world, 4.0f, 0.0f, 0.0f);
        const bool requestAsync = (step == 6);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, requestAsync);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        engine.trackSubmittedFence(fence, requestAsync);
        engine.pollCompletedReadbacks(world, false);
    }

    // 2. Submit +10y jump while the earlier async snapshot may still be pending.
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        world.pendingRadiativeTimeJumpSeconds = 10.0 * 365.25 * 86400.0;
        engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        engine.trackSubmittedFence(fence, false);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        engine.pollCompletedReadbacks(world, false);
    }

    // 3. Move east by another 4 m to expose Domain 3 column 511.
    engine::world::moveSurfaceCameraAndReanchor(world, 4.0f, 0.0f, 0.0f);
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    std::vector<engine::gpu::GpuSurfaceCellState> states;
    const bool downloaded = engine.downloadActiveSurfaceStates(states);
    engine.shutdown();
    if (!downloaded) {
        return false;
    }

    const auto& exposedEdge = states[flatSurfaceIndex(3U, 511U, 256U)];
    const auto& retainedAdj = states[flatSurfaceIndex(3U, 510U, 256U)];
    const std::uint32_t exposedSlot = static_cast<std::uint32_t>(std::lround(exposedEdge.gpuMaterialIndex));
    const std::uint32_t expectedSolidPeridotite =
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Peridotite);

    if (std::abs(exposedEdge.temperatureKelvin - retainedAdj.temperatureKelvin) > 0.25f ||
        exposedEdge.temperatureKelvin > 600.0f ||
        exposedSlot != expectedSolidPeridotite) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#87 post-jump walk reanchor): exposed T=%.3f K (slot %u) vs adjacent T=%.3f K\n",
            exposedEdge.temperatureKelvin, exposedSlot, retainedAdj.temperatureKelvin
        );
        return false;
    }

    // 4. Desktop +10y orbital time-warp -> idle OrbitalGlobe frames -> same-spot landing & Tab return (#87 review):
    //    Active GPU surface buffer epoch stays distinct from cache invalidation until rebuilt from evolved planet.
    {
        engine::world::SimulationWorldState warpWorld = engine::world::createInitialSimulationWorld(42ULL);
        warpWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        warpWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        warpWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        warpWorld.initialPlanetState = planet::initializePlanetState(warpWorld.planetGrid, warpWorld.planetConfiguration);
        warpWorld.currentPlanetState = warpWorld.initialPlanetState;
        warpWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(warpWorld, engine::camera::ViewMode::SurfaceVoxels);
        const auto originalDir = warpWorld.surfaceAnchor.anchorDirection;

        render::simulation::GpuSimulationEngine warpEngine;
        if (!warpEngine.initialize(graphicsDevice, warpWorld)) {
            return false;
        }

        // Queue +10y via standard desktop orbital warp route and drain 8-macro-step frames.
        const double yearSec = 365.25 * 86400.0;
        engine::world::queueOrbitalTimeWarpDuration(warpWorld, 10.0 * yearSec);
        while (engine::world::remainingOrbitalTimeJumpSeconds(warpWorld) > 1.0e-6) {
            warpEngine.preparePendingSurfaceTransition(warpWorld);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            warpEngine.dispatchOrbitalTimeWarpBudget(cmd, warpWorld, 8U);
            warpEngine.dispatchFrameSimulation(cmd, warpWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        // Spend 2 idle paused frames in OrbitalGlobe before landing back at the original anchor.
        for (int idle = 0; idle < 2; ++idle) {
            warpEngine.preparePendingSurfaceTransition(warpWorld);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            warpEngine.dispatchFrameSimulation(cmd, warpWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        // Same-spot landing must rebuild the active surface buffer from the Year-10 cooled planet, NOT Year-0 lava.
        engine::world::landAtPlanetDirection(warpWorld, originalDir);
        warpEngine.preparePendingSurfaceTransition(warpWorld);
        if (!warpEngine.syncCurrentPlanetStateBlocking(warpWorld)) {
            warpEngine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> landedStates;
        const bool ok1 = warpEngine.downloadActiveSurfaceStates(landedStates);
        if (!ok1) {
            warpEngine.shutdown();
            return false;
        }
        const auto planet10y = planet::samplePlanetContinuousAtDirection(
            warpWorld.planetGrid, warpWorld.planetConfiguration, warpWorld.currentPlanetState, originalDir
        );
        const auto& d0Center10y = landedStates[flatSurfaceIndex(0U, 256U, 256U)];
        const std::uint32_t d0Slot10y = static_cast<std::uint32_t>(std::lround(d0Center10y.gpuMaterialIndex));
        if (warpWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
            std::abs(static_cast<double>(d0Center10y.temperatureKelvin) - planet10y.temperatureKelvin) > 0.25 ||
            d0Center10y.temperatureKelvin > 600.0f ||
            d0Slot10y != expectedSolidPeridotite) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#87 idle-orbit same-spot landing after +10y warp): D0=%.3f K (slot %u) vs planet=%.3f K\n",
                d0Center10y.temperatureKelvin, d0Slot10y, planet10y.temperatureKelvin
            );
            warpEngine.shutdown();
            return false;
        }

        // Also test Tab / switchActiveViewMode(SurfaceVoxels) after another +1y warp + 1 idle orbital frame.
        engine::world::queueOrbitalTimeWarpDuration(warpWorld, yearSec);
        while (engine::world::remainingOrbitalTimeJumpSeconds(warpWorld) > 1.0e-6) {
            warpEngine.preparePendingSurfaceTransition(warpWorld);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            warpEngine.dispatchOrbitalTimeWarpBudget(cmd, warpWorld, 8U);
            warpEngine.dispatchFrameSimulation(cmd, warpWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        warpEngine.preparePendingSurfaceTransition(warpWorld);
        engine::world::switchActiveViewMode(warpWorld, engine::camera::ViewMode::SurfaceVoxels);
        warpEngine.preparePendingSurfaceTransition(warpWorld);
        const bool synced11y = warpEngine.syncCurrentPlanetStateBlocking(warpWorld);
        std::vector<engine::gpu::GpuSurfaceCellState> tabStates;
        const bool ok2 = synced11y && warpEngine.downloadActiveSurfaceStates(tabStates);
        warpEngine.shutdown();
        if (!ok2) {
            return false;
        }
        const auto planet11y = planet::samplePlanetContinuousAtDirection(
            warpWorld.planetGrid, warpWorld.planetConfiguration, warpWorld.currentPlanetState, originalDir
        );
        const auto& d0Center11y = tabStates[flatSurfaceIndex(0U, 256U, 256U)];
        if (warpWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
            std::abs(static_cast<double>(d0Center11y.temperatureKelvin) - planet11y.temperatureKelvin) > 0.25) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#87 idle-orbit Tab return after +1y warp): D0=%.3f K vs planet=%.3f K\n",
                d0Center11y.temperatureKelvin, planet11y.temperatureKelvin
            );
            return false;
        }
    }

    // 5. Live walking reanchor followed by paused walking reanchor without extra HUD readback (#87 review):
    //    Pre-step shift sync must stamp the pre-step GPU planet epoch, never the post-increment live clock,
    //    so the following paused shift exposing D3 (511, 256) refreshes from the stepped GPU planet.
    {
        engine::world::SimulationWorldState liveWorld = engine::world::createInitialSimulationWorld(42ULL);
        liveWorld.planetConfiguration.referenceFluidDepthMeters = 1.0;
        liveWorld.planetConfiguration.initialMeanTemperatureKelvin = 2250.0;
        liveWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        liveWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        liveWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        liveWorld.initialPlanetState = planet::initializePlanetState(liveWorld.planetGrid, liveWorld.planetConfiguration);
        liveWorld.currentPlanetState = liveWorld.initialPlanetState;
        liveWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine liveEngine;
        if (!liveEngine.initialize(graphicsDevice, liveWorld)) {
            return false;
        }
        // 6 x 4 m paused east walks.
        for (int step = 0; step < 6; ++step) {
            engine::world::moveSurfaceCameraAndReanchor(liveWorld, 4.0f, 0.0f, 0.0f);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            liveEngine.dispatchFrameSimulation(cmd, liveWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        // 7th 4 m east walk paired with one live 1/60 s microstep (desktop order: clock increments before dispatch).
        liveWorld.isSimulationPaused = false;
        engine::world::moveSurfaceCameraAndReanchor(liveWorld, 4.0f, 0.0f, 0.0f);
        {
            const double liveDt = engine::world::consumeFrameSimulationDeltaSeconds(liveWorld, 1.0 / 60.0);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            liveEngine.dispatchFrameSimulation(cmd, liveWorld, liveDt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        // Pause and walk 4 m east once more to expose D3 (511, 256) with zero HUD diagnostics request.
        liveWorld.isSimulationPaused = true;
        engine::world::moveSurfaceCameraAndReanchor(liveWorld, 4.0f, 0.0f, 0.0f);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            liveEngine.dispatchFrameSimulation(cmd, liveWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> liveStates;
        const bool ok = liveEngine.downloadActiveSurfaceStates(liveStates);
        liveEngine.shutdown();
        if (!ok) {
            return false;
        }
        const auto& exposedD3 = liveStates[flatSurfaceIndex(3U, 511U, 256U)];
        const auto& retainedD3 = liveStates[flatSurfaceIndex(3U, 510U, 256U)];
        if (std::abs(exposedD3.temperatureKelvin - retainedD3.temperatureKelvin) > 1.0e-3f ||
            exposedD3.temperatureKelvin >= 2249.996f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#87 live walk then paused D3 expose): exposed=%.6f K retained=%.6f K\n",
                exposedD3.temperatureKelvin, retainedD3.temperatureKelvin
            );
            return false;
        }
    }

    // 6. Pending walking shift + orbital warp on the SAME command buffer followed by immediate Tab return
    //    while the warp frame's fence is still pending (#87 review):
    //    Unsubmitted planet writes on the open command buffer must never cause a separate blocking download
    //    to stamp pre-warp lava with the post-warp epoch.
    {
        engine::world::SimulationWorldState combinedWorld = engine::world::createInitialSimulationWorld(42ULL);
        combinedWorld.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        combinedWorld.planetConfiguration.initialMeanTemperatureKelvin = 2250.0;
        combinedWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        combinedWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        combinedWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        combinedWorld.initialPlanetState =
            planet::initializePlanetState(combinedWorld.planetGrid, combinedWorld.planetConfiguration);
        combinedWorld.currentPlanetState = combinedWorld.initialPlanetState;
        combinedWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(combinedWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationEngine combinedEngine;
        if (!combinedEngine.initialize(graphicsDevice, combinedWorld)) {
            return false;
        }

        // Desktop frame 1 order: walk 4 m east, then queue +10y orbital warp in the SAME frame.
        engine::world::moveSurfaceCameraAndReanchor(combinedWorld, 4.0f, 0.0f, 0.0f);
        engine::world::queueOrbitalTimeWarpDuration(combinedWorld, 10.0 * 365.25 * 86400.0);
        combinedEngine.preparePendingSurfaceTransition(combinedWorld);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            combinedEngine.dispatchOrbitalTimeWarpBudget(cmd, combinedWorld, 8U);
            combinedEngine.dispatchFrameSimulation(
                cmd, combinedWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            combinedEngine.trackSubmittedFence(fence, false);
        }

        // Desktop frame 2 immediately without waiting for idle: nonblocking poll + Tab return to SurfaceVoxels.
        combinedEngine.pollCompletedReadbacks(combinedWorld, false);
        engine::world::switchActiveViewMode(combinedWorld, engine::camera::ViewMode::SurfaceVoxels);
        combinedEngine.preparePendingSurfaceTransition(combinedWorld);

        std::vector<engine::gpu::GpuSurfaceCellState> rebuiltStates;
        const bool okSurface = combinedEngine.downloadActiveSurfaceStates(rebuiltStates);
        const bool okPlanet = combinedEngine.syncCurrentPlanetStateBlocking(combinedWorld);
        combinedEngine.shutdown();
        if (!okSurface || !okPlanet) {
            return false;
        }
        const auto planetSample = planet::samplePlanetContinuousAtDirection(
            combinedWorld.planetGrid,
            combinedWorld.planetConfiguration,
            combinedWorld.currentPlanetState,
            combinedWorld.surfaceAnchor.anchorDirection
        );
        const auto& d0Center = rebuiltStates[flatSurfaceIndex(0U, 256U, 256U)];
        if (combinedWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
            std::abs(static_cast<double>(d0Center.temperatureKelvin) - planetSample.temperatureKelvin) > 0.5 ||
            d0Center.temperatureKelvin > 1500.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#87 combined walk+warp immediate Tab return): D0=%.3f K vs planet=%.3f K\n",
                d0Center.temperatureKelvin, planetSample.temperatureKelvin
            );
            return false;
        }
    }
    return true;
}

bool verifyResetAndOrbitalJumpSameFrame91(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    auto runScenario = [&](bool evolveBeforeReset, bool combineSameFrame,
                           double& outWorldElapsed, std::uint64_t& outWorldSteps, double& outRemainingWarp,
                           double& outGpuPlanetElapsed, std::uint64_t& outGpuPlanetSteps,
                           double& outPlanetTempK, double& outLandedSurfaceTempK) -> bool {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        world.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        world.planetConfiguration.initialMeanTemperatureKelvin = 2250.0;
        world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
        world.currentPlanetState = world.initialPlanetState;
        world.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world)) {
            return false;
        }

        // Optional already-evolved control: cool the world for +10y before hitting Reset.
        if (evolveBeforeReset) {
            engine::world::queueOrbitalTimeWarpDuration(world, 10.0 * 365.25 * 86400.0);
            while (engine::world::remainingOrbitalTimeJumpSeconds(world) > 1.0e-6) {
                engine.preparePendingSurfaceTransition(world);
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                engine.dispatchOrbitalTimeWarpBudget(cmd, world, 8U);
                engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
                SDL_SubmitGPUCommandBuffer(cmd);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }

        engine::world::resetSimulationWorld(world);
        if (combineSameFrame) {
            engine::world::queueOrbitalTimeWarpDuration(world, 86400.0);
            engine.preparePendingSurfaceTransition(world);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            engine.dispatchOrbitalTimeWarpBudget(cmd, world, 8U);
            engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        } else {
            // Split-frame control: commit reset frame first, then queue +1d on the following frame.
            engine.preparePendingSurfaceTransition(world);
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            engine::world::queueOrbitalTimeWarpDuration(world, 86400.0);
            engine.preparePendingSurfaceTransition(world);
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                engine.dispatchOrbitalTimeWarpBudget(cmd, world, 8U);
                engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
        }

        const bool okSync = engine.syncCurrentPlanetStateBlocking(world);
        engine::world::landAtPlanetDirection(world, world.surfaceAnchor.anchorDirection);
        engine.preparePendingSurfaceTransition(world);
        std::vector<engine::gpu::GpuSurfaceCellState> landedStates;
        const bool okSurf = engine.downloadActiveSurfaceStates(landedStates);
        engine.shutdown();
        if (!okSync || !okSurf || world.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
            return false;
        }
        const auto planetSample = planet::samplePlanetContinuousAtDirection(
            world.planetGrid, world.planetConfiguration, world.currentPlanetState, world.surfaceAnchor.anchorDirection
        );
        outWorldElapsed = world.elapsedSimulationSeconds;
        outWorldSteps = world.completedSimulationSteps;
        outRemainingWarp = engine::world::remainingOrbitalTimeJumpSeconds(world);
        outGpuPlanetElapsed = world.currentPlanetState.elapsedTimeSeconds;
        outGpuPlanetSteps = world.currentPlanetState.completedStepCount;
        outPlanetTempK = planetSample.temperatureKelvin;
        outLandedSurfaceTempK = static_cast<double>(landedStates[flatSurfaceIndex(0U, 256U, 256U)].temperatureKelvin);
        return true;
    };

    for (bool evolved : {false, true}) {
        double sameWTime = 0.0, sameRem = 0.0, sameGTime = 0.0, samePT = 0.0, sameST = 0.0;
        double splitWTime = 0.0, splitRem = 0.0, splitGTime = 0.0, splitPT = 0.0, splitST = 0.0;
        std::uint64_t sameWSteps = 0ULL, sameGSteps = 0ULL, splitWSteps = 0ULL, splitGSteps = 0ULL;
        if (!runScenario(evolved, true, sameWTime, sameWSteps, sameRem, sameGTime, sameGSteps, samePT, sameST) ||
            !runScenario(evolved, false, splitWTime, splitWSteps, splitRem, splitGTime, splitGSteps, splitPT, splitST)) {
            return false;
        }
        if (std::abs(sameWTime - 86400.0) > 1.0e-6 || sameWSteps != 4ULL || sameRem > 1.0e-6 ||
            std::abs(sameGTime - splitGTime) > 1.0e-6 || sameGSteps != splitGSteps ||
            std::abs(samePT - splitPT) > 1.0e-3 || std::abs(sameST - splitST) > 1.0e-3 ||
            samePT > 2240.0) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#91 reset+1d evolved=%d): same(t=%.1f/%llu gpu=%.1f/%llu pT=%.4f sT=%.4f) vs split(gpu=%.1f/%llu pT=%.4f sT=%.4f)\n",
                evolved ? 1 : 0, sameWTime, static_cast<unsigned long long>(sameWSteps),
                sameGTime, static_cast<unsigned long long>(sameGSteps), samePT, sameST,
                splitGTime, static_cast<unsigned long long>(splitGSteps), splitPT, splitST
            );
            return false;
        }
    }
    return true;
}

bool verifyDerivedProbeHorizonAndFlightLimits120(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::engine;

    // 1. Exact #120 reproduction (seed 42, Fly, camera 1,000 km above local origin):
    //    - Real Metal GPU SurfaceProbe misses D3 for both rays.
    //    - Pitch -0.5501911 rad (~2,800 km sphere hit) AND -0.5332897 rad (~3,200 km sphere hit) BOTH report HUD hits.
    //    - True sky above horizon limb reports miss; nadir hits cleanly from 1,000 km and 30,000 km max flight altitude.
    //    - Shifted D3 boundary (non-zero remainder) transitions seamlessly from GPU probe to horizon fallback.
    {
        world::SimulationWorldState world = world::createInitialSimulationWorld(42ULL);
        world.isSimulationPaused = true;
        world::switchActiveViewMode(world, camera::ViewMode::SurfaceVoxels);
        world.cameraState.isWalkModeEnabled = false;
        world.cameraState.surfaceYawRadians = 0.0f;

        render::simulation::GpuSimulationEngine eng;
        if (!eng.initialize(graphicsDevice, world)) {
            return false;
        }

        auto runProbeAndReport = [&](float altitudeMeters, float yawRadians, float pitchRadians,
                                     gpu::GpuSurfaceProbeResult& outGpuProbe) {
            world.cameraState.surfacePositionMeters = glm::vec3{0.0f, altitudeMeters, 0.0f};
            world.cameraState.surfaceYawRadians = yawRadians;
            world.cameraState.surfacePitchRadians = pitchRadians;
            const auto ray = camera::computeCameraRayFromNormalizedScreen(
                world.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
            );
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            eng.dispatchFrameSimulation(cmd, world, 0.0, ray.origin, ray.directionUnit, false);
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            eng.trackSubmittedFence(fence, false);
            eng.pollCompletedReadbacks(world, true);
            outGpuProbe = eng.latestProbeResult();
            return world::buildFrameDiagnosticReport(world, outGpuProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
        };

        gpu::GpuSurfaceProbeResult probe2800{}, probe3200{}, probeSky1000{}, probeNadir1000{}, probeNadir30000{}, probeSky30000{};
        const auto rep2800 = runProbeAndReport(1000000.0f, 0.0f, -0.5501911f, probe2800);
        const auto rep3200 = runProbeAndReport(1000000.0f, 0.0f, -0.5332897f, probe3200);
        const auto repSky1000 = runProbeAndReport(1000000.0f, 0.0f, -0.45f, probeSky1000);
        const auto repNadir1000 = runProbeAndReport(1000000.0f, 0.0f, -1.55f, probeNadir1000);
        const auto repNadir30000 = runProbeAndReport(30000000.0f, 0.0f, -1.55f, probeNadir30000);
        const auto repSky30000 = runProbeAndReport(30000000.0f, 0.0f, -1.20f, probeSky30000);

        const double horiz2800Km =
            std::hypot(rep2800.inspectedVoxelColumn.localEastMeters, rep2800.inspectedVoxelColumn.localNorthMeters) * 1.0e-3;
        const double horiz3200Km =
            std::hypot(rep3200.inspectedVoxelColumn.localEastMeters, rep3200.inspectedVoxelColumn.localNorthMeters) * 1.0e-3;
        if (probe2800.hitFoundFlag >= 0.5f || probe3200.hitFoundFlag >= 0.5f ||
            !rep2800.inspectedVoxelColumn.hasValidHit || horiz2800Km < 2200.0 || horiz2800Km > 2600.0 ||
            !rep3200.inspectedVoxelColumn.hasValidHit || horiz3200Km < 2550.0 || horiz3200Km > 2950.0 ||
            repSky1000.inspectedVoxelColumn.hasValidHit ||
            !repNadir1000.inspectedVoxelColumn.hasValidHit ||
            !repNadir30000.inspectedVoxelColumn.hasValidHit ||
            repSky30000.inspectedVoxelColumn.hasValidHit) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#120 horizon raycast): gpu=(%.0f,%.0f) hit2800=%d(%.1f km) hit3200=%d(%.1f km) sky1000=%d nadir1000=%d nadir30000=%d sky30000=%d\n",
                probe2800.hitFoundFlag, probe3200.hitFoundFlag,
                rep2800.inspectedVoxelColumn.hasValidHit ? 1 : 0, horiz2800Km,
                rep3200.inspectedVoxelColumn.hasValidHit ? 1 : 0, horiz3200Km,
                repSky1000.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                repNadir1000.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                repNadir30000.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                repSky30000.inspectedVoxelColumn.hasValidHit ? 1 : 0
            );
            eng.shutdown();
            return false;
        }

        // Shift anchor East by 20 m (5 x 4 m reanchors) so Domain 3 has non-zero shift remainder (~+20 m),
        // then verify D3 handoff just inside vs just outside the shifted East edge at 5 km altitude.
        world.cameraState.surfacePositionMeters = glm::vec3{0.0f, 5000.0f, 0.0f};
        for (int s = 0; s < 5; ++s) {
            world::moveSurfaceCameraAndReanchor(world, 4.0f, 0.0f, 0.0f);
        }
        gpu::GpuSurfaceProbeResult probeInsideD3{}, probeOutsideD3{};
        const float eastYaw = 0.5f * std::numbers::pi_v<float>;
        const float pitchInsideD3 = -std::atan2(5000.0f, 15800.0f);
        const float pitchOutsideD3 = -std::atan2(5000.0f, 16600.0f);
        const auto repInsideD3 = runProbeAndReport(5000.0f, eastYaw, pitchInsideD3, probeInsideD3);
        const auto repOutsideD3 = runProbeAndReport(5000.0f, eastYaw, pitchOutsideD3, probeOutsideD3);
        if (std::abs(probeInsideD3.domain3RemainderEastMeters - 20.0f) > 1.0f ||
            probeInsideD3.hitFoundFlag < 0.5f || !repInsideD3.inspectedVoxelColumn.hasValidHit ||
            probeOutsideD3.hitFoundFlag >= 0.5f || !repOutsideD3.inspectedVoxelColumn.hasValidHit ||
            repOutsideD3.inspectedVoxelColumn.localEastMeters < 16300.0) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#120 shifted D3 transition): remE3=%.2f inside(gpu=%.0f,hud=%d,E=%.1f) outside(gpu=%.0f,hud=%d,E=%.1f)\n",
                probeInsideD3.domain3RemainderEastMeters,
                probeInsideD3.hitFoundFlag, repInsideD3.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                repInsideD3.inspectedVoxelColumn.localEastMeters,
                probeOutsideD3.hitFoundFlag, repOutsideD3.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                repOutsideD3.inspectedVoxelColumn.localEastMeters
            );
            eng.shutdown();
            return false;
        }
        eng.shutdown();
        std::printf(
            "[test-gpu] #120 derived horizon raycast: 1000km(-0.5502=%.1fkm, -0.5333=%.1fkm, sky=0, nadir=1) | 30000km(nadir=1, sky=0) | shiftedD3(remE=%.0fm)=PASS\n",
            horiz2800Km, horiz3200Km, probeInsideD3.domain3RemainderEastMeters
        );
    }

    // 2. Derived flight collision boundary, steep 5,000 m cliff at 2,000 m AGL, basin-below-datum cliff at 2,500 m AGL,
    //    exact safeUnprobedFeetY boundary & steep dive clamping, and anchor reanchor continuity (#120).
    {
        world::SimulationWorldState flyWorld = world::createInitialSimulationWorld(42ULL);
        flyWorld.isSimulationPaused = true;
        world::switchActiveViewMode(flyWorld, camera::ViewMode::SurfaceVoxels);

        const float safeFeetY = player::computeSafeUnprobedFlightFeetElevationMeters(flyWorld, 0.0f);
        if (safeFeetY <= 11000.0f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#120 safe ceiling too low): safeFeetY=%.2f m\n", safeFeetY);
            return false;
        }

        render::simulation::GpuSimulationEngine eng;
        if (!eng.initialize(graphicsDevice, flyWorld)) {
            return false;
        }
        std::vector<gpu::GpuSurfaceCellState> states;
        if (!eng.downloadActiveSurfaceStates(states)) {
            eng.shutdown();
            return false;
        }

        auto uploadBedrockProfile = [&](auto bedrockFn) -> bool {
            const float planetRefDepthF = static_cast<float>(flyWorld.planetConfiguration.referenceFluidDepthMeters);
            for (std::uint32_t d = 0U; d < gpu::gpuSurfaceDomainCount; ++d) {
                const float dx = gpu::gpuSurfaceDomainSpacingMeters[d];
                const float halfSpan = static_cast<float>(gpu::computeGpuSurfaceDomainHalfExtentMeters(d));
                const float refD = gpu::gpuSurfaceDomainReferenceDepthMeters[d];
                const std::size_t base = static_cast<std::size_t>(d) * gpu::gpuSurfaceCellsPerDomain;
                for (std::uint32_t n = 0U; n < gpu::gpuSurfaceDomainDimension; ++n) {
                    for (std::uint32_t e = 0U; e < gpu::gpuSurfaceDomainDimension; ++e) {
                        const float eastM = (static_cast<float>(e) + 0.5f) * dx - halfSpan;
                        auto& c = states[base + static_cast<std::size_t>(n) * gpu::gpuSurfaceDomainDimension + e];
                        c.fluidDepthMeters = refD;
                        c.bedrockElevationMeters = bedrockFn(eastM);
                        c.temperatureKelvin = 320.0f;
                        c.solidFraction = 1.0f;
                        c.thermalColumnDepthMeters = planetRefDepthF;
                        c.momentumEastMetersSquaredPerSecond = 0.0f;
                        c.momentumNorthMetersSquaredPerSecond = 0.0f;
                    }
                }
            }
            return eng.uploadSurfaceStatesBlocking(states);
        };

        auto syncProbe = [&]() {
            const auto r = camera::computeCameraRayFromNormalizedScreen(
                flyWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
            );
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            eng.dispatchFrameSimulation(cmd, flyWorld, 0.0, r.origin, r.directionUnit, false);
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            eng.trackSubmittedFence(fence, false);
            eng.pollCompletedReadbacks(flyWorld, true);
        };

        const float eyeH = flyWorld.cameraState.eyeHeightAboveSurfaceMeters;
        const double R = flyWorld.planetConfiguration.planetRadiusMeters;

        // 2a. Steep 5,000 m cliff at E >= +20.0 m (beyond coarse +/-16 m patch) while flying at 2,000 m AGL!
        //     Old code disabled verified coverage at 2,000 m AGL; derived coverage must reanchor & stop before E = 20 m.
        if (!uploadBedrockProfile([](float eastM) { return (eastM >= 20.0f) ? 5000.0f : 0.0f; })) {
            eng.shutdown();
            return false;
        }
        const auto startAnchor2a = flyWorld.surfaceAnchor;
        const std::uint64_t startGen2a = flyWorld.surfaceAnchorGeneration;
        flyWorld.cameraState.isWalkModeEnabled = false;
        flyWorld.cameraState.surfaceYawRadians = 0.0f;
        flyWorld.cameraState.surfacePitchRadians = 0.0f;
        flyWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 2400.0f; // 40 m/frame @ 60 Hz
        flyWorld.cameraState.surfacePositionMeters = glm::vec3{-1.0f, 2000.0f + eyeH, 0.0f};
        for (int step = 0; step < 3; ++step) {
            syncProbe();
            player::PlayerLocomotionCommand flyEast{};
            flyEast.rightInput = 1.0f;
            player::stepPlayerLocomotion(flyWorld, flyEast, 1.0 / 60.0);
            const auto deltaDir = simulation::math::subtractVectors(
                flyWorld.surfaceAnchor.anchorDirection, startAnchor2a.anchorDirection
            );
            const double worldEast =
                simulation::math::computeDotProduct(deltaDir, startAnchor2a.eastAxis) * R +
                static_cast<double>(flyWorld.cameraState.surfacePositionMeters.x);
            if (worldEast >= 20.0 || (step == 0 && worldEast > 15.0)) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#120 2km AGL 5km cliff): step=%d worldEast=%.3f m (must stay < 20.0, step0 <= 15.0)\n",
                    step, worldEast
                );
                eng.shutdown();
                return false;
            }
        }
        if (flyWorld.surfaceAnchorGeneration <= startGen2a) {
            std::fprintf(stderr, "[test-gpu] FAILED (#120 2km AGL expected anchor reanchor during approach)\n");
            eng.shutdown();
            return false;
        }

        // 2b. Deep basin (-3,000 m) next to 0 m plateau at E >= +10.0 m: at feetY = -500 m (2,500 m AGL > 2,000 m!),
        //     verified coverage MUST stay active and block penetration into the 0 m continental wall.
        flyWorld.pendingGpuShiftEastMeters = 0.0;
        flyWorld.pendingGpuShiftNorthMeters = 0.0;
        if (!uploadBedrockProfile([](float eastM) { return (eastM >= 10.0f) ? 0.0f : -3000.0f; })) {
            eng.shutdown();
            return false;
        }
        const auto startAnchor2b = flyWorld.surfaceAnchor;
        flyWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, -500.0f + eyeH, 0.0f};
        flyWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 2400.0f;
        syncProbe();
        {
            player::PlayerLocomotionCommand flyEast{};
            flyEast.rightInput = 1.0f;
            player::stepPlayerLocomotion(flyWorld, flyEast, 1.0 / 60.0);
            const auto deltaDir = simulation::math::subtractVectors(
                flyWorld.surfaceAnchor.anchorDirection, startAnchor2b.anchorDirection
            );
            const double worldEast =
                simulation::math::computeDotProduct(deltaDir, startAnchor2b.eastAxis) * R +
                static_cast<double>(flyWorld.cameraState.surfacePositionMeters.x);
            if (worldEast >= 10.0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#120 -3km basin 2.5km AGL wall): worldEast=%.3f m (must < 10.0)\n",
                    worldEast
                );
                eng.shutdown();
                return false;
            }
        }

        // 2c. Exact safeUnprobedFeetY boundary & steep dive clamping & fast high-altitude reanchor:
        if (!uploadBedrockProfile([](float /*eastM*/) { return 0.0f; })) {
            eng.shutdown();
            return false;
        }
        flyWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 10000.0f; // 166.67 m/frame @ 60 Hz

        // Just below safeFeetY: horizontal step clamped to coarse verified radius <= 15.68 m.
        const auto preBelowAnchor = flyWorld.surfaceAnchor;
        flyWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, (safeFeetY - 10.0f) + eyeH, 0.0f};
        syncProbe();
        {
            player::PlayerLocomotionCommand flyEast{};
            flyEast.rightInput = 1.0f;
            player::stepPlayerLocomotion(flyWorld, flyEast, 1.0 / 60.0);
            const auto d = simulation::math::subtractVectors(
                flyWorld.surfaceAnchor.anchorDirection, preBelowAnchor.anchorDirection
            );
            const double movedBelow =
                simulation::math::computeDotProduct(d, preBelowAnchor.eastAxis) * R +
                static_cast<double>(flyWorld.cameraState.surfacePositionMeters.x);
            if (movedBelow > 15.70 || movedBelow < 10.0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#120 just-below ceiling cap): moved=%.3f m (expected in [10, 15.68])\n",
                    movedBelow
                );
                eng.shutdown();
                return false;
            }
        }

        // Just above safeFeetY: unprobed fast flight (> 150 m/frame) succeeds across anchor reanchor.
        const auto preAboveAnchor = flyWorld.surfaceAnchor;
        const std::uint64_t preAboveGen = flyWorld.surfaceAnchorGeneration;
        flyWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, (safeFeetY + 100.0f) + eyeH, 0.0f};
        {
            player::PlayerLocomotionCommand flyEast{};
            flyEast.rightInput = 1.0f;
            player::stepPlayerLocomotion(flyWorld, flyEast, 1.0 / 60.0);
            const auto d = simulation::math::subtractVectors(
                flyWorld.surfaceAnchor.anchorDirection, preAboveAnchor.anchorDirection
            );
            const double movedAbove =
                simulation::math::computeDotProduct(d, preAboveAnchor.eastAxis) * R +
                static_cast<double>(flyWorld.cameraState.surfacePositionMeters.x);
            if (movedAbove < 150.0 || flyWorld.surfaceAnchorGeneration <= preAboveGen) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#120 above ceiling fast flight): moved=%.2f m gen=%llu->%llu\n",
                    movedAbove, static_cast<unsigned long long>(preAboveGen),
                    static_cast<unsigned long long>(flyWorld.surfaceAnchorGeneration)
                );
                eng.shutdown();
                return false;
            }
        }

        // Steep high-speed dive from above safeFeetY: arrival clamps cleanly to safeFeetY before entering envelope.
        flyWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, (safeFeetY + 400.0f) + eyeH, 0.0f};
        flyWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 60000.0f; // 1,000 m/frame @ 60 Hz
        {
            player::PlayerLocomotionCommand diveDown{};
            diveDown.ascendInput = -1.0f;
            player::stepPlayerLocomotion(flyWorld, diveDown, 1.0 / 60.0);
            const float landedFeetY = flyWorld.cameraState.surfacePositionMeters.y - eyeH;
            if (std::abs(landedFeetY - safeFeetY) > 0.05f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#120 dive clamp at ceiling): landedFeetY=%.2f m (expected %.2f m)\n",
                    landedFeetY, safeFeetY
                );
                eng.shutdown();
                return false;
            }
        }

        eng.shutdown();
        std::printf(
            "[test-gpu] #120 derived flight collision limits: safeCeiling=%.1f m | 2kmAGL-5kmCliff=PASS | -3kmBasin-2.5kmAGL=PASS | boundary+diveClamp+reanchor=PASS\n",
            safeFeetY
        );
    }

    // 3. Exact 40 km local-domain visibility gate vs 45 km GPU SurfaceProbe reach (#120 P2 review finding):
    //    Seed 42 with +500 m injected local relief across D0..D3, aiming straight down and diagonally into D3.
    //    - <= 40 km (39 km, 40 km, and slanted ~41.5 km ray into D3 from 39 km): local domains are visible, so
    //      HUD reports the GPU local hit (~ +488.6 m).
    //    - > 40 km (40,001 m and 41,000 m, both strictly inside 45 km GPU probe reach): GPU probe still records a
    //      raw local hit in VRAM, but HUD ignores the hidden local hit and reports the planetary surface (~ -11.36 m),
    //      and Shift+Click crosshair teleport refuses the hidden local hit.
    {
        world::SimulationWorldState boundaryWorld = world::createInitialSimulationWorld(42ULL);
        boundaryWorld.isSimulationPaused = true;
        world::switchActiveViewMode(boundaryWorld, camera::ViewMode::SurfaceVoxels);
        boundaryWorld.cameraState.isWalkModeEnabled = false;

        render::simulation::GpuSimulationEngine boundaryEngine;
        if (!boundaryEngine.initialize(graphicsDevice, boundaryWorld)) {
            return false;
        }

        std::vector<gpu::GpuSurfaceCellState> localSurfaceStates;
        if (!boundaryEngine.downloadActiveSurfaceStates(localSurfaceStates)) {
            boundaryEngine.shutdown();
            return false;
        }
        constexpr float injectedLocalReliefMeters = 500.0f;
        for (gpu::GpuSurfaceCellState& surfaceCell : localSurfaceStates) {
            surfaceCell.bedrockElevationMeters += injectedLocalReliefMeters;
        }
        if (!boundaryEngine.uploadSurfaceStatesBlocking(localSurfaceStates)) {
            boundaryEngine.shutdown();
            return false;
        }

        const auto anchorPlanetarySample = simulation::planet::samplePlanetContinuousAtDirection(
            boundaryWorld.planetGrid,
            boundaryWorld.planetConfiguration,
            boundaryWorld.currentPlanetState,
            boundaryWorld.surfaceAnchor.anchorDirection
        );
        const double expectedPlanetaryElevationMeters = anchorPlanetarySample.surfaceElevationOffsetMeters;
        const double expectedLocalElevationMeters =
            expectedPlanetaryElevationMeters + static_cast<double>(injectedLocalReliefMeters);

        auto probeAndBuildReport = [&](
            float cameraHeightMeters,
            float cameraYawRadians,
            float cameraPitchRadians,
            gpu::GpuSurfaceProbeResult& outputProbeResult
        ) {
            boundaryWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, cameraHeightMeters, 0.0f};
            boundaryWorld.cameraState.surfaceYawRadians = cameraYawRadians;
            boundaryWorld.cameraState.surfacePitchRadians = cameraPitchRadians;
            const camera::CameraRay probeRay = camera::computeCameraRayFromNormalizedScreen(
                boundaryWorld.cameraState,
                camera::ViewMode::SurfaceVoxels,
                16.0f / 10.0f,
                0.5f,
                0.5f
            );
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            boundaryEngine.dispatchFrameSimulation(
                commandBuffer,
                boundaryWorld,
                0.0,
                probeRay.origin,
                probeRay.directionUnit,
                false
            );
            SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            boundaryEngine.trackSubmittedFence(submittedFence, false);
            boundaryEngine.pollCompletedReadbacks(boundaryWorld, true);
            outputProbeResult = boundaryEngine.latestProbeResult();
            return world::buildFrameDiagnosticReport(
                boundaryWorld,
                outputProbeResult,
                16.0f / 10.0f,
                0.5f,
                0.5f,
                60.0
            );
        };

        // 0.0055 deg from exact nadir avoids cross((0,-1,0),(0,1,0)) degeneracy while hitting ~4 m from anchor in D0.
        constexpr float straightDownPitchRadians = -1.5707f;
        gpu::GpuSurfaceProbeResult probeAt39Kilometers{};
        gpu::GpuSurfaceProbeResult probeAt40Kilometers{};
        gpu::GpuSurfaceProbeResult probeAt40001Meters{};
        gpu::GpuSurfaceProbeResult probeAt41Kilometers{};

        const auto reportAt39Kilometers =
            probeAndBuildReport(39000.0f, 0.0f, straightDownPitchRadians, probeAt39Kilometers);
        const auto reportAt40Kilometers =
            probeAndBuildReport(40000.0f, 0.0f, straightDownPitchRadians, probeAt40Kilometers);
        const auto reportAt40001Meters =
            probeAndBuildReport(40001.0f, 0.0f, straightDownPitchRadians, probeAt40001Meters);
        const auto reportAt41Kilometers =
            probeAndBuildReport(41000.0f, 0.0f, straightDownPitchRadians, probeAt41Kilometers);

        const double reportedElevationAt39Kilometers =
            reportAt39Kilometers.inspectedVoxelColumn.continuousSurfaceHeightMeters;
        const double reportedElevationAt40Kilometers =
            reportAt40Kilometers.inspectedVoxelColumn.continuousSurfaceHeightMeters;
        const double reportedElevationAt40001Meters =
            reportAt40001Meters.inspectedVoxelColumn.continuousSurfaceHeightMeters;
        const double reportedElevationAt41Kilometers =
            reportAt41Kilometers.inspectedVoxelColumn.continuousSurfaceHeightMeters;

        const bool belowBoundaryPassed =
            (probeAt39Kilometers.hitFoundFlag > 0.5f) &&
            reportAt39Kilometers.inspectedVoxelColumn.hasValidHit &&
            (std::abs(reportedElevationAt39Kilometers - expectedLocalElevationMeters) < 5.0) &&
            (probeAt40Kilometers.hitFoundFlag > 0.5f) &&
            reportAt40Kilometers.inspectedVoxelColumn.hasValidHit &&
            (std::abs(reportedElevationAt40Kilometers - expectedLocalElevationMeters) < 5.0);

        const bool aboveBoundaryOverlapPassed =
            (probeAt40001Meters.hitFoundFlag > 0.5f) &&
            (std::abs(static_cast<double>(probeAt40001Meters.hitSurfaceHeightMeters) - expectedLocalElevationMeters) < 5.0) &&
            reportAt40001Meters.inspectedVoxelColumn.hasValidHit &&
            (std::abs(reportedElevationAt40001Meters - expectedPlanetaryElevationMeters) < 5.0) &&
            (probeAt41Kilometers.hitFoundFlag > 0.5f) &&
            (std::abs(static_cast<double>(probeAt41Kilometers.hitSurfaceHeightMeters) - expectedLocalElevationMeters) < 5.0) &&
            reportAt41Kilometers.inspectedVoxelColumn.hasValidHit &&
            (std::abs(reportedElevationAt41Kilometers - expectedPlanetaryElevationMeters) < 5.0) &&
            (std::abs(static_cast<double>(probeAt41Kilometers.hitSurfaceHeightMeters) - reportedElevationAt41Kilometers) > 495.0);

        // Shift+Click crosshair teleport must also refuse the hidden local probe hit above 40 km.
        boundaryWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 41000.0f, 0.0f};
        boundaryWorld.latestSurfaceProbeResult = probeAt41Kilometers;
        const bool immediateTeleportAt41Kilometers = player::teleportPlayerToCrosshairTarget(boundaryWorld);
        boundaryWorld.pendingCrosshairTeleport = true;
        boundaryWorld.pendingTeleportRayOriginMeters = glm::vec3{0.0f, 41000.0f, 0.0f};
        boundaryWorld.pendingTeleportRayDirectionUnit = glm::vec3{0.0f, -1.0f, 0.0f};
        boundaryWorld.pendingTeleportAnchorGeneration = boundaryWorld.surfaceAnchorGeneration;
        const bool pendingTeleportAt41Kilometers = player::completePendingCrosshairTeleport(boundaryWorld);
        const bool teleportGatePassed =
            !immediateTeleportAt41Kilometers &&
            !pendingTeleportAt41Kilometers &&
            !boundaryWorld.pendingCrosshairTeleport &&
            (std::abs(boundaryWorld.cameraState.surfacePositionMeters.y - 41000.0f) < 0.01f);

        // Slanted ray from 39 km altitude aiming into unmorphed Domain 3 at (E = +11 km, N = +11 km):
        // slant distance ~41.5 km (> 40 km visibility altitude, < 45 km probe reach), while local domains are visible.
        const float slantedTargetHorizontalMeters = std::hypot(11000.0f, 11000.0f);
        const float slantedTargetDropMeters = 39000.0f - static_cast<float>(expectedLocalElevationMeters);
        const float slantedYawRadians = 0.25f * std::numbers::pi_v<float>;
        const float slantedPitchRadians = -std::atan2(slantedTargetDropMeters, slantedTargetHorizontalMeters);
        gpu::GpuSurfaceProbeResult probeSlantedAt39Kilometers{};
        const auto reportSlantedAt39Kilometers =
            probeAndBuildReport(39000.0f, slantedYawRadians, slantedPitchRadians, probeSlantedAt39Kilometers);
        const double slantedDistanceMeters = std::hypot(
            39000.0 - reportSlantedAt39Kilometers.inspectedVoxelColumn.continuousSurfaceHeightMeters,
            std::hypot(
                reportSlantedAt39Kilometers.inspectedVoxelColumn.localEastMeters,
                reportSlantedAt39Kilometers.inspectedVoxelColumn.localNorthMeters
            )
        );
        const auto slantedTargetAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
            boundaryWorld.planetGrid,
            boundaryWorld.surfaceAnchor,
            reportSlantedAt39Kilometers.inspectedVoxelColumn.localEastMeters,
            reportSlantedAt39Kilometers.inspectedVoxelColumn.localNorthMeters
        );
        const auto slantedPlanetarySample = simulation::planet::samplePlanetContinuousAtDirection(
            boundaryWorld.planetGrid,
            boundaryWorld.planetConfiguration,
            boundaryWorld.currentPlanetState,
            slantedTargetAnchor.anchorDirection
        );
        const double expectedSlantedLocalElevationMeters =
            slantedPlanetarySample.surfaceElevationOffsetMeters + static_cast<double>(injectedLocalReliefMeters);
        const bool slantedDomain3Passed =
            (probeSlantedAt39Kilometers.hitFoundFlag > 0.5f) &&
            (std::abs(probeSlantedAt39Kilometers.hitDomainIndex - 3.0f) < 0.5f) &&
            reportSlantedAt39Kilometers.inspectedVoxelColumn.hasValidHit &&
            (slantedDistanceMeters > gpu::gpuSurfaceLocalDomainsMaxAltitudeMeters) &&
            (slantedDistanceMeters < static_cast<double>(gpu::gpuSurfaceProbeMaxDistanceMeters)) &&
            (std::abs(
                 reportSlantedAt39Kilometers.inspectedVoxelColumn.continuousSurfaceHeightMeters -
                 expectedSlantedLocalElevationMeters
             ) < 25.0);

        // Exact #120 P2 review reproduction: from local origin at 37.5 km and exact 40,000 m altitude,
        // aim obliquely at the visible Domain 3 corner (E = 16,000 m, N = 16,000 m, slant ~45.8 km > 45 km).
        // GPU probe MUST hit D3 near E = N = 16,000 m (NOT miss and let HUD report a false exit hit at 16,320 m).
        auto aimPitchToDomain3Point = [&](
            double cameraHeightMeters,
            double targetEastMeters,
            double targetNorthMeters,
            double targetElevationMeters
        ) noexcept -> float {
            const double horizontalMeters = std::hypot(targetEastMeters, targetNorthMeters);
            const double planetRadius = boundaryWorld.planetConfiguration.planetRadiusMeters;
            const double curvatureDropMeters = (horizontalMeters * horizontalMeters) / (2.0 * planetRadius);
            const double curvedTargetHeightMeters = targetElevationMeters - curvatureDropMeters;
            return -static_cast<float>(std::atan2(cameraHeightMeters - curvedTargetHeightMeters, horizontalMeters));
        };

        const auto cornerAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
            boundaryWorld.planetGrid, boundaryWorld.surfaceAnchor, 16000.0, 16000.0
        );
        const auto cornerPlanetarySample = simulation::planet::samplePlanetContinuousAtDirection(
            boundaryWorld.planetGrid,
            boundaryWorld.planetConfiguration,
            boundaryWorld.currentPlanetState,
            cornerAnchor.anchorDirection
        );
        // At E = N = 16,000 m, D3 is inside its outer Delaunay morph collar (morphed to planetary elevation by 16,256 m).
        const double expectedCornerSurfaceElevationMeters = cornerPlanetarySample.surfaceElevationOffsetMeters;

        const float cornerYawRadians = 0.25f * std::numbers::pi_v<float>;
        const float cornerPitchAt37500Meters =
            aimPitchToDomain3Point(37500.0, 16000.0, 16000.0, expectedCornerSurfaceElevationMeters);
        const float cornerPitchAt40000Meters =
            aimPitchToDomain3Point(40000.0, 16000.0, 16000.0, expectedCornerSurfaceElevationMeters);

        gpu::GpuSurfaceProbeResult probeCornerAt37500Meters{};
        gpu::GpuSurfaceProbeResult probeCornerAt40000Meters{};
        const auto reportCornerAt37500Meters =
            probeAndBuildReport(37500.0f, cornerYawRadians, cornerPitchAt37500Meters, probeCornerAt37500Meters);
        const auto reportCornerAt40000Meters =
            probeAndBuildReport(40000.0f, cornerYawRadians, cornerPitchAt40000Meters, probeCornerAt40000Meters);
        const double corner40KilometersSlantMeters = std::hypot(
            40000.0 - reportCornerAt40000Meters.inspectedVoxelColumn.continuousSurfaceHeightMeters,
            std::hypot(
                reportCornerAt40000Meters.inspectedVoxelColumn.localEastMeters,
                reportCornerAt40000Meters.inspectedVoxelColumn.localNorthMeters
            )
        );

        const bool cornerAt40KilometersPassed =
            (probeCornerAt37500Meters.hitFoundFlag > 0.5f) &&
            (std::abs(probeCornerAt37500Meters.hitDomainIndex - 3.0f) < 0.5f) &&
            (std::abs(reportCornerAt37500Meters.inspectedVoxelColumn.localEastMeters - 16000.0) < 40.0) &&
            (std::abs(reportCornerAt37500Meters.inspectedVoxelColumn.localNorthMeters - 16000.0) < 40.0) &&
            (probeCornerAt40000Meters.hitFoundFlag > 0.5f) &&
            (std::abs(probeCornerAt40000Meters.hitDomainIndex - 3.0f) < 0.5f) &&
            reportCornerAt40000Meters.inspectedVoxelColumn.hasValidHit &&
            (corner40KilometersSlantMeters > 45500.0) &&
            (std::abs(reportCornerAt40000Meters.inspectedVoxelColumn.localEastMeters - 16000.0) < 40.0) &&
            (std::abs(reportCornerAt40000Meters.inspectedVoxelColumn.localNorthMeters - 16000.0) < 40.0) &&
            (std::abs(
                 reportCornerAt40000Meters.inspectedVoxelColumn.continuousSurfaceHeightMeters -
                 expectedCornerSurfaceElevationMeters
             ) < 50.0);

        // Planetary fallback branch must NEVER fabricate a hit at the D3 clip exit boundary (E = N = 16,320 m)
        // when the ray exits D3 already strictly underground (prevClearance <= 0 at tBegin).
        gpu::GpuSurfaceProbeResult missedProbeAt40Kilometers = probeCornerAt40000Meters;
        missedProbeAt40Kilometers.hitFoundFlag = 0.0f;
        boundaryWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 40000.0f, 0.0f};
        boundaryWorld.cameraState.surfaceYawRadians = cornerYawRadians;
        boundaryWorld.cameraState.surfacePitchRadians = cornerPitchAt40000Meters;
        const auto undergroundExitReport = world::buildFrameDiagnosticReport(
            boundaryWorld,
            missedProbeAt40Kilometers,
            16.0f / 10.0f,
            0.5f,
            0.5f,
            60.0
        );
        const bool undergroundExitRejected = !undergroundExitReport.inspectedVoxelColumn.hasValidHit;

        // Deep negative relief (-8,000 m basin) + non-zero D3 shift remainder (+24 m E/N) from exact 40,000 m altitude
        // aiming at unmorphed D3 corner (E = N = 14,800 m, slant ~52.4 km > 52 km): GPU probe MUST still hit D3.
        for (gpu::GpuSurfaceCellState& surfaceCell : localSurfaceStates) {
            surfaceCell.bedrockElevationMeters -= (injectedLocalReliefMeters + 8000.0f);
        }
        if (!boundaryEngine.uploadSurfaceStatesBlocking(localSurfaceStates)) {
            boundaryEngine.shutdown();
            return false;
        }
        world::moveSurfaceCameraAndReanchor(boundaryWorld, 24.0f, 0.0f, -24.0f);
        {
            SDL_GPUCommandBuffer* shiftCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            boundaryEngine.dispatchFrameSimulation(
                shiftCommandBuffer, boundaryWorld, 0.0, glm::vec3{0.0f, 40000.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* shiftFence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
            boundaryEngine.trackSubmittedFence(shiftFence, false);
            boundaryEngine.pollCompletedReadbacks(boundaryWorld, true);
        }
        const double expectedNegativeBasinElevationMeters = expectedPlanetaryElevationMeters - 8000.0;
        // Aim at unmorphed D3 corner (E = N = 11,200 m, inside D3's 0.70 * 16,384 = 11,469 m morph onset)
        // with -8,000 m relief and +24 m E/N shift remainder: slant distance ~= 50.6 km (> 50 km, > 45 km old limit).
        const float negativeCornerPitchAt40000Meters =
            aimPitchToDomain3Point(40000.0, 11200.0, 11200.0, expectedNegativeBasinElevationMeters);
        gpu::GpuSurfaceProbeResult probeNegativeCornerAt40000Meters{};
        const auto reportNegativeCornerAt40000Meters = probeAndBuildReport(
            40000.0f, cornerYawRadians, negativeCornerPitchAt40000Meters, probeNegativeCornerAt40000Meters
        );
        const double negativeCornerSlantMeters = std::hypot(
            40000.0 - reportNegativeCornerAt40000Meters.inspectedVoxelColumn.continuousSurfaceHeightMeters,
            std::hypot(
                reportNegativeCornerAt40000Meters.inspectedVoxelColumn.localEastMeters,
                reportNegativeCornerAt40000Meters.inspectedVoxelColumn.localNorthMeters
            )
        );
        const bool negativeBasinCornerPassed =
            (probeNegativeCornerAt40000Meters.hitFoundFlag > 0.5f) &&
            (std::abs(probeNegativeCornerAt40000Meters.hitDomainIndex - 3.0f) < 0.5f) &&
            reportNegativeCornerAt40000Meters.inspectedVoxelColumn.hasValidHit &&
            (negativeCornerSlantMeters > 50000.0) &&
            (std::abs(reportNegativeCornerAt40000Meters.inspectedVoxelColumn.localEastMeters - 11200.0) < 80.0) &&
            (std::abs(reportNegativeCornerAt40000Meters.inspectedVoxelColumn.localNorthMeters - 11200.0) < 80.0) &&
            (std::abs(
                 reportNegativeCornerAt40000Meters.inspectedVoxelColumn.continuousSurfaceHeightMeters -
                 expectedNegativeBasinElevationMeters
             ) < 50.0);

        if (!belowBoundaryPassed || !aboveBoundaryOverlapPassed || !teleportGatePassed ||
            !slantedDomain3Passed || !cornerAt40KilometersPassed ||
            !undergroundExitRejected || !negativeBasinCornerPassed) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#120 40km visibility gate): planet=%.3f local=%.3f | 39km(gpu=%.0f hud=%.3f) 40km(gpu=%.0f hud=%.3f) 40001m(gpu=%.0f/%.3f hud=%.3f) 41km(gpu=%.0f/%.3f hud=%.3f) teleportPassed=%d slanted39km(gpu=%.0f dom=%.0f dist=%.1fm hud=%.3f exp=%.3f) corner40km(gpu=%.0f dom=%.0f slant=%.1fm E=%.1f N=%.1f hud=%.3f exp=%.3f) undergroundExitRejected=%d negBasinCorner(gpu=%.0f dom=%.0f slant=%.1fm E=%.1f N=%.1f hud=%.3f exp=%.3f)\n",
                expectedPlanetaryElevationMeters,
                expectedLocalElevationMeters,
                probeAt39Kilometers.hitFoundFlag,
                reportedElevationAt39Kilometers,
                probeAt40Kilometers.hitFoundFlag,
                reportedElevationAt40Kilometers,
                probeAt40001Meters.hitFoundFlag,
                probeAt40001Meters.hitSurfaceHeightMeters,
                reportedElevationAt40001Meters,
                probeAt41Kilometers.hitFoundFlag,
                probeAt41Kilometers.hitSurfaceHeightMeters,
                reportedElevationAt41Kilometers,
                teleportGatePassed ? 1 : 0,
                probeSlantedAt39Kilometers.hitFoundFlag,
                probeSlantedAt39Kilometers.hitDomainIndex,
                slantedDistanceMeters,
                reportSlantedAt39Kilometers.inspectedVoxelColumn.continuousSurfaceHeightMeters,
                expectedSlantedLocalElevationMeters,
                probeCornerAt40000Meters.hitFoundFlag,
                probeCornerAt40000Meters.hitDomainIndex,
                corner40KilometersSlantMeters,
                reportCornerAt40000Meters.inspectedVoxelColumn.localEastMeters,
                reportCornerAt40000Meters.inspectedVoxelColumn.localNorthMeters,
                reportCornerAt40000Meters.inspectedVoxelColumn.continuousSurfaceHeightMeters,
                expectedCornerSurfaceElevationMeters,
                undergroundExitRejected ? 1 : 0,
                probeNegativeCornerAt40000Meters.hitFoundFlag,
                probeNegativeCornerAt40000Meters.hitDomainIndex,
                negativeCornerSlantMeters,
                reportNegativeCornerAt40000Meters.inspectedVoxelColumn.localEastMeters,
                reportNegativeCornerAt40000Meters.inspectedVoxelColumn.localNorthMeters,
                reportNegativeCornerAt40000Meters.inspectedVoxelColumn.continuousSurfaceHeightMeters,
                expectedNegativeBasinElevationMeters
            );
            boundaryEngine.shutdown();
            return false;
        }

        // 3b. #120 P2 review regression: single-cell 64 m wide +1,000 m ridge in Domain 3 at E = 7,872 m
        //     and E = 9,856 m viewed horizontally East from altitude 500 m (shallow grazing ray must NEVER
        //     leap over a 64 m D3 ridge cell).
        {
            world::SimulationWorldState ridgeWorld = world::createInitialSimulationWorld(42ULL);
            ridgeWorld.isSimulationPaused = true;
            world::switchActiveViewMode(ridgeWorld, camera::ViewMode::SurfaceVoxels);
            ridgeWorld.cameraState.isWalkModeEnabled = false;

            render::simulation::GpuSimulationEngine ridgeEngine;
            if (!ridgeEngine.initialize(graphicsDevice, ridgeWorld)) {
                boundaryEngine.shutdown();
                return false;
            }
            std::vector<gpu::GpuSurfaceCellState> ridgeStates;
            if (!ridgeEngine.downloadActiveSurfaceStates(ridgeStates)) {
                ridgeEngine.shutdown();
                boundaryEngine.shutdown();
                return false;
            }

            const float planetRefDepthMeters =
                static_cast<float>(ridgeWorld.planetConfiguration.referenceFluidDepthMeters);
            auto verifySingleDomain3RidgeAtEast = [&](float ridgeStartEastMeters, double& outHitEastMeters) -> bool {
                const float ridgeEndEastMeters = ridgeStartEastMeters + 64.0f;
                for (std::uint32_t domainIndex = 0U; domainIndex < gpu::gpuSurfaceDomainCount; ++domainIndex) {
                    const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
                    const float halfSpanMeters = static_cast<float>(gpu::computeGpuSurfaceDomainHalfExtentMeters(domainIndex));
                    const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                    const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * gpu::gpuSurfaceCellsPerDomain;
                    for (std::uint32_t northIndex = 0U; northIndex < gpu::gpuSurfaceDomainDimension; ++northIndex) {
                        for (std::uint32_t eastIndex = 0U; eastIndex < gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                            const float cellEastMeters = (static_cast<float>(eastIndex) + 0.5f) * spacingMeters - halfSpanMeters;
                            auto& cell = ridgeStates[domainBase + static_cast<std::size_t>(northIndex) * gpu::gpuSurfaceDomainDimension + eastIndex];
                            cell.fluidDepthMeters = referenceDepthMeters;
                            cell.bedrockElevationMeters =
                                (cellEastMeters >= ridgeStartEastMeters && cellEastMeters < ridgeEndEastMeters) ? 1000.0f : 0.0f;
                            cell.temperatureKelvin = 320.0f;
                            cell.solidFraction = 1.0f;
                            cell.thermalColumnDepthMeters = planetRefDepthMeters;
                        }
                    }
                }
                if (!ridgeEngine.uploadSurfaceStatesBlocking(ridgeStates)) {
                    return false;
                }
                ridgeWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 500.0f, 0.0f};
                ridgeWorld.cameraState.surfaceYawRadians = 0.5f * std::numbers::pi_v<float>; // Horizontal East (+X)
                ridgeWorld.cameraState.surfacePitchRadians = 0.0f;
                const camera::CameraRay eastRay = camera::computeCameraRayFromNormalizedScreen(
                    ridgeWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
                );
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                ridgeEngine.dispatchFrameSimulation(
                    commandBuffer, ridgeWorld, 0.0, eastRay.origin, eastRay.directionUnit, false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                ridgeEngine.trackSubmittedFence(fence, false);
                ridgeEngine.pollCompletedReadbacks(ridgeWorld, true);
                const gpu::GpuSurfaceProbeResult probe = ridgeEngine.latestProbeResult();
                const auto report = world::buildFrameDiagnosticReport(ridgeWorld, probe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
                outHitEastMeters = report.inspectedVoxelColumn.localEastMeters;
                return (probe.hitFoundFlag > 0.5f) &&
                       (std::abs(probe.hitDomainIndex - 3.0f) < 0.5f) &&
                       report.inspectedVoxelColumn.hasValidHit &&
                       (outHitEastMeters >= static_cast<double>(ridgeStartEastMeters) - 5.0) &&
                       (outHitEastMeters <= static_cast<double>(ridgeEndEastMeters) + 5.0);
            };

            double ridgeHitEast7872 = 0.0;
            double ridgeHitEast9856 = 0.0;
            const bool ridge7872Passed = verifySingleDomain3RidgeAtEast(7872.0f, ridgeHitEast7872);
            const bool ridge9856Passed = verifySingleDomain3RidgeAtEast(9856.0f, ridgeHitEast9856);

            // 3c. #120 P2 corner-clip regression: single 64 x 64 m +1,000 m D3 pillar at
            //     E in [7872, 7936), N in [4224, 4288) viewed horizontally from (0, 500, 0) across its
            //     corner with short chord lengths (~12.76 m, ~21.24 m, ~29.72 m) plus center hit.
            for (std::uint32_t domainIndex = 0U; domainIndex < gpu::gpuSurfaceDomainCount; ++domainIndex) {
                const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
                const float halfSpanMeters = static_cast<float>(gpu::computeGpuSurfaceDomainHalfExtentMeters(domainIndex));
                const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * gpu::gpuSurfaceCellsPerDomain;
                for (std::uint32_t northIndex = 0U; northIndex < gpu::gpuSurfaceDomainDimension; ++northIndex) {
                    const float cellNorthMeters = (static_cast<float>(northIndex) + 0.5f) * spacingMeters - halfSpanMeters;
                    for (std::uint32_t eastIndex = 0U; eastIndex < gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                        const float cellEastMeters = (static_cast<float>(eastIndex) + 0.5f) * spacingMeters - halfSpanMeters;
                        auto& cell = ridgeStates[domainBase + static_cast<std::size_t>(northIndex) * gpu::gpuSurfaceDomainDimension + eastIndex];
                        const bool inSingleCellPillar =
                            (cellEastMeters >= 7872.0f && cellEastMeters < 7936.0f) &&
                            (cellNorthMeters >= 4224.0f && cellNorthMeters < 4288.0f);
                        cell.fluidDepthMeters = referenceDepthMeters;
                        cell.bedrockElevationMeters = inSingleCellPillar ? 1000.0f : 0.0f;
                        cell.temperatureKelvin = 320.0f;
                        cell.solidFraction = 1.0f;
                        cell.thermalColumnDepthMeters = planetRefDepthMeters;
                    }
                }
            }
            bool cornerClipAllPassed = ridgeEngine.uploadSurfaceStatesBlocking(ridgeStates);
            // Target points on the South face N = 4224 m yielding short corner chord lengths across the 64x64 m cell:
            // E = 7924.8 m (~12.76 m chord), E = 7917.4 m (~21.24 m chord), E = 7909.9 m (~29.72 m chord), center (7904, 4256).
            constexpr std::array<std::pair<double, double>, 4> cornerTargets = {{
                {7924.8, 4224.0},
                {7917.4, 4224.0},
                {7909.9, 4224.0},
                {7904.0, 4256.0},
            }};
            double worstCornerNorthErrorMeters = 0.0;
            for (const auto& [targetEastMeters, targetNorthMeters] : cornerTargets) {
                if (!cornerClipAllPassed) {
                    break;
                }
                ridgeWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 500.0f, 0.0f};
                ridgeWorld.cameraState.surfaceYawRadians =
                    static_cast<float>(std::atan2(targetEastMeters, targetNorthMeters));
                ridgeWorld.cameraState.surfacePitchRadians = 0.0f;
                const camera::CameraRay cornerRay = camera::computeCameraRayFromNormalizedScreen(
                    ridgeWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
                );
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                ridgeEngine.dispatchFrameSimulation(
                    commandBuffer, ridgeWorld, 0.0, cornerRay.origin, cornerRay.directionUnit, false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                ridgeEngine.trackSubmittedFence(fence, false);
                ridgeEngine.pollCompletedReadbacks(ridgeWorld, true);
                const gpu::GpuSurfaceProbeResult probe = ridgeEngine.latestProbeResult();
                const auto report = world::buildFrameDiagnosticReport(ridgeWorld, probe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
                const double hitEast = report.inspectedVoxelColumn.localEastMeters;
                const double hitNorth = report.inspectedVoxelColumn.localNorthMeters;
                worstCornerNorthErrorMeters = std::max(worstCornerNorthErrorMeters, std::abs(hitNorth - 4224.0));
                if (probe.hitFoundFlag <= 0.5f || std::abs(probe.hitDomainIndex - 3.0f) >= 0.5f ||
                    !report.inspectedVoxelColumn.hasValidHit ||
                    hitEast < 7868.0 || hitEast > 7940.0 || hitNorth < 4220.0 || hitNorth > 4292.0) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#120 P2 corner-clip 64x64m D3 pillar target=(%.1f,%.1f)): hit=%.0f dom=%.0f got=(%.2f,%.2f)\n",
                        targetEastMeters, targetNorthMeters, probe.hitFoundFlag, probe.hitDomainIndex, hitEast, hitNorth
                    );
                    cornerClipAllPassed = false;
                }
            }
            // 3d. #120 review P2 smooth bilinear interior extremum regression:
            //     4 neighboring D3 cell centers (379,322)=0 m, (380,322)=120 m, (379,323)=120 m, (380,323)=0 m
            //     form a smooth bilinear saddle (hMax - hMin = 120 <= 128 m cliff threshold) whose interior
            //     peak along the (+E,+N) ray from (7826, 4158) lies at (7946, 4278) with raw height 65.859375 m
            //     (curved 59.46790 m). Verify positive grazing hits (-0.30 m and -0.02 m below peak) AND
            //     negative grazing misses (+0.05 m and +0.50 m above peak).
            for (std::uint32_t domainIndex = 0U; domainIndex < gpu::gpuSurfaceDomainCount; ++domainIndex) {
                const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * gpu::gpuSurfaceCellsPerDomain;
                for (std::uint32_t northIndex = 0U; northIndex < gpu::gpuSurfaceDomainDimension; ++northIndex) {
                    for (std::uint32_t eastIndex = 0U; eastIndex < gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                        auto& cell =
                            ridgeStates[domainBase + static_cast<std::size_t>(northIndex) * gpu::gpuSurfaceDomainDimension + eastIndex];
                        const bool isElevatedSaddleCorner =
                            (domainIndex == 3U) &&
                            ((eastIndex == 380U && northIndex == 322U) || (eastIndex == 379U && northIndex == 323U));
                        cell.fluidDepthMeters = referenceDepthMeters;
                        cell.bedrockElevationMeters = isElevatedSaddleCorner ? 120.0f : 0.0f;
                        cell.temperatureKelvin = 320.0f;
                        cell.solidFraction = 1.0f;
                        cell.thermalColumnDepthMeters = planetRefDepthMeters;
                    }
                }
            }
            bool bilinearSaddlePassed = ridgeEngine.uploadSurfaceStatesBlocking(ridgeStates);
            auto dispatchExplicitProbeRay = [&](const glm::vec3& rayOriginMeters,
                                                const glm::vec3& rayDirectionUnit,
                                                gpu::GpuSurfaceProbeResult& probeOut) {
                ridgeWorld.cameraState.surfacePositionMeters = rayOriginMeters;
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                ridgeEngine.dispatchFrameSimulation(
                    commandBuffer, ridgeWorld, 0.0, rayOriginMeters, glm::normalize(rayDirectionUnit), false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                ridgeEngine.trackSubmittedFence(fence, false);
                ridgeEngine.pollCompletedReadbacks(ridgeWorld, true);
                probeOut = ridgeEngine.latestProbeResult();
            };

            gpu::GpuSurfaceProbeResult verticalPeakProbe{};
            gpu::GpuSurfaceProbeResult positiveGraze30cmProbe{};
            gpu::GpuSurfaceProbeResult positiveGraze2cmProbe{};
            gpu::GpuSurfaceProbeResult negativeGraze5cmProbe{};
            gpu::GpuSurfaceProbeResult negativeGraze50cmProbe{};
            double verticalPeakCurvedY = 0.0;
            if (bilinearSaddlePassed) {
                dispatchExplicitProbeRay(glm::vec3{7946.0f, 150.0f, -4278.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, verticalPeakProbe);
                const double planetRadiusMeters = ridgeWorld.planetConfiguration.planetRadiusMeters;
                const double peakDistanceSquared = 7946.0 * 7946.0 + 4278.0 * 4278.0;
                const double peakCurvatureDropMeters =
                    (peakDistanceSquared / (2.0 * planetRadiusMeters)) *
                    (1.0 - peakDistanceSquared / (12.0 * planetRadiusMeters * planetRadiusMeters));
                verticalPeakCurvedY = static_cast<double>(verticalPeakProbe.hitSurfaceHeightMeters) - peakCurvatureDropMeters;

                const glm::vec3 diagonalDirectionUnit = glm::normalize(glm::vec3{1.0f, 0.0f, -1.0f});
                dispatchExplicitProbeRay(
                    glm::vec3{7826.0f, static_cast<float>(verticalPeakCurvedY - 0.30), -4158.0f},
                    diagonalDirectionUnit,
                    positiveGraze30cmProbe
                );
                dispatchExplicitProbeRay(
                    glm::vec3{7826.0f, static_cast<float>(verticalPeakCurvedY - 0.02), -4158.0f},
                    diagonalDirectionUnit,
                    positiveGraze2cmProbe
                );
                dispatchExplicitProbeRay(
                    glm::vec3{7826.0f, static_cast<float>(verticalPeakCurvedY + 0.05), -4158.0f},
                    diagonalDirectionUnit,
                    negativeGraze5cmProbe
                );
                dispatchExplicitProbeRay(
                    glm::vec3{7826.0f, static_cast<float>(verticalPeakCurvedY + 0.50), -4158.0f},
                    diagonalDirectionUnit,
                    negativeGraze50cmProbe
                );

                bilinearSaddlePassed =
                    (verticalPeakProbe.hitFoundFlag > 0.5f) &&
                    (std::abs(verticalPeakProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                    (std::abs(verticalPeakProbe.hitSurfaceHeightMeters - 65.859375f) < 0.02f) &&
                    (positiveGraze30cmProbe.hitFoundFlag > 0.5f) &&
                    (std::abs(positiveGraze30cmProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                    (std::abs(positiveGraze30cmProbe.hitEastMeters - 7946.0f) < 12.0f) &&
                    (std::abs(positiveGraze30cmProbe.hitNorthMeters - 4278.0f) < 12.0f) &&
                    (positiveGraze2cmProbe.hitFoundFlag > 0.5f) &&
                    (std::abs(positiveGraze2cmProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                    (std::abs(positiveGraze2cmProbe.hitEastMeters - 7946.0f) < 6.0f) &&
                    (std::abs(positiveGraze2cmProbe.hitNorthMeters - 4278.0f) < 6.0f) &&
                    (negativeGraze5cmProbe.hitFoundFlag < 0.5f) &&
                    (negativeGraze50cmProbe.hitFoundFlag < 0.5f);
            }

            // 3e. #120 review P2 bidirectional cliff-to-smooth transition inside a single D3 cell:
            //     Adjacent northern-row D3 cells (378,323)=1000 m and (379,323)=120 m over a flat 0 m plane
            //     place an internal dual-quad cliff/smooth discontinuity at E = 7904 m (centerline of cell 379).
            //     At N = 4272 m: E = 7903 m is uninterpolated (-6.334 m curved), while E = 7905 m is smooth
            //     bilinear (+23.195 m curved, decreasing monotonically eastward to 0 m at E = 7968 m).
            //     Verify eastward and westward rays at 22 m both hit, eastward 8 m hits at 7904 m, and
            //     both directions at 28 m cleanly miss.
            for (std::uint32_t domainIndex = 0U; domainIndex < gpu::gpuSurfaceDomainCount; ++domainIndex) {
                const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * gpu::gpuSurfaceCellsPerDomain;
                for (std::uint32_t northIndex = 0U; northIndex < gpu::gpuSurfaceDomainDimension; ++northIndex) {
                    for (std::uint32_t eastIndex = 0U; eastIndex < gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                        auto& cell =
                            ridgeStates[domainBase + static_cast<std::size_t>(northIndex) * gpu::gpuSurfaceDomainDimension + eastIndex];
                        float bedrockElevation = 0.0f;
                        if (domainIndex == 3U && northIndex == 323U) {
                            if (eastIndex == 378U) {
                                bedrockElevation = 1000.0f;
                            } else if (eastIndex == 379U) {
                                bedrockElevation = 120.0f;
                            }
                        }
                        cell.fluidDepthMeters = referenceDepthMeters;
                        cell.bedrockElevationMeters = bedrockElevation;
                        cell.temperatureKelvin = 320.0f;
                        cell.solidFraction = 1.0f;
                        cell.thermalColumnDepthMeters = planetRefDepthMeters;
                    }
                }
            }
            bool cliffToSmoothPassed = ridgeEngine.uploadSurfaceStatesBlocking(ridgeStates);
            gpu::GpuSurfaceProbeResult verticalBeforeEdgeProbe{};
            gpu::GpuSurfaceProbeResult verticalAfterEdgeProbe{};
            gpu::GpuSurfaceProbeResult eastward22mProbe{};
            gpu::GpuSurfaceProbeResult westward22mProbe{};
            gpu::GpuSurfaceProbeResult eastward8mProbe{};
            gpu::GpuSurfaceProbeResult eastward28mProbe{};
            gpu::GpuSurfaceProbeResult westward28mProbe{};
            double beforeEdgeCurvedY = 0.0;
            double afterEdgeCurvedY = 0.0;
            if (cliffToSmoothPassed) {
                const double planetRadiusMeters = ridgeWorld.planetConfiguration.planetRadiusMeters;
                auto computeCurvedY = [&](double eastMeters, double northMeters, double rawElevationMeters) {
                    const double distanceSquared = eastMeters * eastMeters + northMeters * northMeters;
                    const double dropMeters =
                        (distanceSquared / (2.0 * planetRadiusMeters)) *
                        (1.0 - distanceSquared / (12.0 * planetRadiusMeters * planetRadiusMeters));
                    return rawElevationMeters - dropMeters;
                };
                dispatchExplicitProbeRay(glm::vec3{7903.0f, 150.0f, -4272.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, verticalBeforeEdgeProbe);
                dispatchExplicitProbeRay(glm::vec3{7905.0f, 150.0f, -4272.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, verticalAfterEdgeProbe);
                beforeEdgeCurvedY = computeCurvedY(7903.0, 4272.0, verticalBeforeEdgeProbe.hitSurfaceHeightMeters);
                afterEdgeCurvedY = computeCurvedY(7905.0, 4272.0, verticalAfterEdgeProbe.hitSurfaceHeightMeters);

                dispatchExplicitProbeRay(glm::vec3{7750.0f, 22.0f, -4272.0f}, glm::vec3{1.0f, 0.0f, 0.0f}, eastward22mProbe);
                dispatchExplicitProbeRay(glm::vec3{8050.0f, 22.0f, -4272.0f}, glm::vec3{-1.0f, 0.0f, 0.0f}, westward22mProbe);
                dispatchExplicitProbeRay(glm::vec3{7750.0f, 8.0f, -4272.0f}, glm::vec3{1.0f, 0.0f, 0.0f}, eastward8mProbe);
                dispatchExplicitProbeRay(glm::vec3{7750.0f, 28.0f, -4272.0f}, glm::vec3{1.0f, 0.0f, 0.0f}, eastward28mProbe);
                dispatchExplicitProbeRay(glm::vec3{8050.0f, 28.0f, -4272.0f}, glm::vec3{-1.0f, 0.0f, 0.0f}, westward28mProbe);

                cliffToSmoothPassed =
                    (verticalBeforeEdgeProbe.hitFoundFlag > 0.5f) &&
                    (verticalAfterEdgeProbe.hitFoundFlag > 0.5f) &&
                    (std::abs(beforeEdgeCurvedY - (-6.334)) < 0.05) &&
                    (std::abs(afterEdgeCurvedY - 23.195) < 0.05) &&
                    (eastward22mProbe.hitFoundFlag > 0.5f) &&
                    (std::abs(eastward22mProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                    (std::abs(eastward22mProbe.hitEastMeters - 7904.0f) < 0.25f) &&
                    (westward22mProbe.hitFoundFlag > 0.5f) &&
                    (std::abs(westward22mProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                    (std::abs(westward22mProbe.hitEastMeters - 7907.539f) < 0.25f) &&
                    (eastward8mProbe.hitFoundFlag > 0.5f) &&
                    (std::abs(eastward8mProbe.hitEastMeters - 7904.0f) < 0.25f) &&
                    (eastward28mProbe.hitFoundFlag < 0.5f) &&
                    (westward28mProbe.hitFoundFlag < 0.5f);
            }

            // 3f. #120 P2 review regression: bidirectional ~39.6 km oblique cliff-to-smooth centerline hits.
            //     At ~39.6 km slant distance (1 FP32 ULP = 3.90625 mm), a +1 mm nudge rounds back onto E = 7904.0 m
            //     and would snap floor() onto the adjacent lower cliff quad (0.0 m raw instead of ~30.0 m).
            //     Verify BOTH orientations against short-range controls:
            //       - Unmirrored ((378,323)=1000 m, (379,323)=120 m) from West (0, 39000, 4272) -> (7904, 22, 4272)
            //       - Mirrored   ((379,323)=120 m,  (380,323)=1000 m) from East (15000, 39000, 4272) -> (7904, 22, 4272)
            const glm::vec3 targetPositionMeters{7904.0f, 22.0f, -4272.0f};
            gpu::GpuSurfaceProbeResult unmirroredShortControlProbe{};
            gpu::GpuSurfaceProbeResult unmirroredOblique39KilometersProbe{};
            gpu::GpuSurfaceProbeResult mirroredShortControlProbe{};
            gpu::GpuSurfaceProbeResult mirroredOblique39KilometersProbe{};
            bool obliqueCliffToSmoothPassed = cliffToSmoothPassed;
            if (obliqueCliffToSmoothPassed) {
                const glm::vec3 unmirroredShortOriginMeters{7870.0f, 150.0f, -4272.0f};
                const glm::vec3 unmirroredLongOriginMeters{0.0f, 39000.0f, -4272.0f};
                dispatchExplicitProbeRay(
                    unmirroredShortOriginMeters,
                    targetPositionMeters - unmirroredShortOriginMeters,
                    unmirroredShortControlProbe
                );
                dispatchExplicitProbeRay(
                    unmirroredLongOriginMeters,
                    targetPositionMeters - unmirroredLongOriginMeters,
                    unmirroredOblique39KilometersProbe
                );

                // Upload mirrored 3e profile: (379,323)=120 m, (380,323)=1000 m on flat 0 m plane.
                for (std::uint32_t domainIndex = 0U; domainIndex < gpu::gpuSurfaceDomainCount; ++domainIndex) {
                    const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                    const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * gpu::gpuSurfaceCellsPerDomain;
                    for (std::uint32_t northIndex = 0U; northIndex < gpu::gpuSurfaceDomainDimension; ++northIndex) {
                        for (std::uint32_t eastIndex = 0U; eastIndex < gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                            auto& cell =
                                ridgeStates[domainBase + static_cast<std::size_t>(northIndex) * gpu::gpuSurfaceDomainDimension + eastIndex];
                            float bedrockElevation = 0.0f;
                            if (domainIndex == 3U && northIndex == 323U) {
                                if (eastIndex == 379U) {
                                    bedrockElevation = 120.0f;
                                } else if (eastIndex == 380U) {
                                    bedrockElevation = 1000.0f;
                                }
                            }
                            cell.fluidDepthMeters = referenceDepthMeters;
                            cell.bedrockElevationMeters = bedrockElevation;
                            cell.temperatureKelvin = 320.0f;
                            cell.solidFraction = 1.0f;
                            cell.thermalColumnDepthMeters = planetRefDepthMeters;
                        }
                    }
                }
                obliqueCliffToSmoothPassed = ridgeEngine.uploadSurfaceStatesBlocking(ridgeStates);
                if (obliqueCliffToSmoothPassed) {
                    const glm::vec3 mirroredShortOriginMeters{7938.0f, 150.0f, -4272.0f};
                    const glm::vec3 mirroredLongOriginMeters{15000.0f, 39000.0f, -4272.0f};
                    dispatchExplicitProbeRay(
                        mirroredShortOriginMeters,
                        targetPositionMeters - mirroredShortOriginMeters,
                        mirroredShortControlProbe
                    );
                    dispatchExplicitProbeRay(
                        mirroredLongOriginMeters,
                        targetPositionMeters - mirroredLongOriginMeters,
                        mirroredOblique39KilometersProbe
                    );

                    const bool unmirroredPassed =
                        (unmirroredShortControlProbe.hitFoundFlag > 0.5f) &&
                        (std::abs(unmirroredShortControlProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                        (std::abs(unmirroredShortControlProbe.hitEastMeters - 7904.0f) < 0.25f) &&
                        (std::abs(unmirroredShortControlProbe.hitSurfaceHeightMeters - 30.0f) < 0.1f) &&
                        (unmirroredOblique39KilometersProbe.hitFoundFlag > 0.5f) &&
                        (std::abs(unmirroredOblique39KilometersProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                        (std::abs(unmirroredOblique39KilometersProbe.hitEastMeters - 7904.0f) < 0.25f) &&
                        (std::abs(unmirroredOblique39KilometersProbe.hitSurfaceHeightMeters - 30.0f) < 0.1f) &&
                        (std::abs(
                             unmirroredOblique39KilometersProbe.hitSurfaceHeightMeters -
                             unmirroredShortControlProbe.hitSurfaceHeightMeters
                         ) < 0.1f);
                    const bool mirroredPassed =
                        (mirroredShortControlProbe.hitFoundFlag > 0.5f) &&
                        (std::abs(mirroredShortControlProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                        (std::abs(mirroredShortControlProbe.hitEastMeters - 7904.0f) < 0.25f) &&
                        (std::abs(mirroredShortControlProbe.hitSurfaceHeightMeters - 30.0f) < 0.1f) &&
                        (mirroredOblique39KilometersProbe.hitFoundFlag > 0.5f) &&
                        (std::abs(mirroredOblique39KilometersProbe.hitDomainIndex - 3.0f) < 0.5f) &&
                        (std::abs(mirroredOblique39KilometersProbe.hitEastMeters - 7904.0f) < 0.25f) &&
                        (std::abs(mirroredOblique39KilometersProbe.hitSurfaceHeightMeters - 30.0f) < 0.1f) &&
                        (std::abs(
                             mirroredOblique39KilometersProbe.hitSurfaceHeightMeters -
                             mirroredShortControlProbe.hitSurfaceHeightMeters
                         ) < 0.1f);
                    obliqueCliffToSmoothPassed = unmirroredPassed && mirroredPassed;
                }
            }

            ridgeEngine.shutdown();
            if (!ridge7872Passed || !ridge9856Passed || !cornerClipAllPassed || !bilinearSaddlePassed ||
                !cliffToSmoothPassed || !obliqueCliffToSmoothPassed) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#120 P2 shallow 64m D3 ridge/pillar/saddle/transition): hit7872=%d(%.2f m) hit9856=%d(%.2f m) cornerClips=%d saddle=%d transition=%d oblique39km=%d "
                    "(before=%.3f after=%.3f east22=%.0f@%.3f west22=%.0f@%.3f east8=%.0f@%.3f miss28=%.0f/%.0f | "
                    "westShort=%.0f@%.3f(h=%.3f) west39km=%.0f@%.3f(h=%.3f) eastShort=%.0f@%.3f(h=%.3f) east39km=%.0f@%.3f(h=%.3f))\n",
                    ridge7872Passed ? 1 : 0, ridgeHitEast7872,
                    ridge9856Passed ? 1 : 0, ridgeHitEast9856,
                    cornerClipAllPassed ? 1 : 0,
                    bilinearSaddlePassed ? 1 : 0,
                    cliffToSmoothPassed ? 1 : 0,
                    obliqueCliffToSmoothPassed ? 1 : 0,
                    beforeEdgeCurvedY,
                    afterEdgeCurvedY,
                    eastward22mProbe.hitFoundFlag,
                    eastward22mProbe.hitEastMeters,
                    westward22mProbe.hitFoundFlag,
                    westward22mProbe.hitEastMeters,
                    eastward8mProbe.hitFoundFlag,
                    eastward8mProbe.hitEastMeters,
                    eastward28mProbe.hitFoundFlag,
                    westward28mProbe.hitFoundFlag,
                    unmirroredShortControlProbe.hitFoundFlag,
                    unmirroredShortControlProbe.hitEastMeters,
                    unmirroredShortControlProbe.hitSurfaceHeightMeters,
                    unmirroredOblique39KilometersProbe.hitFoundFlag,
                    unmirroredOblique39KilometersProbe.hitEastMeters,
                    unmirroredOblique39KilometersProbe.hitSurfaceHeightMeters,
                    mirroredShortControlProbe.hitFoundFlag,
                    mirroredShortControlProbe.hitEastMeters,
                    mirroredShortControlProbe.hitSurfaceHeightMeters,
                    mirroredOblique39KilometersProbe.hitFoundFlag,
                    mirroredOblique39KilometersProbe.hitEastMeters,
                    mirroredOblique39KilometersProbe.hitSurfaceHeightMeters
                );
                boundaryEngine.shutdown();
                return false;
            }
            std::printf(
                "[test-gpu] #120 P2 shallow 64m D3 DDA ridge, corner-clip, bilinear saddle & cliff-smooth transition: "
                "E7872=%.2f m | E9856=%.2f m | maxCornerErr=%.2f m | "
                "saddle(peakRaw=%.5fm curved=%.5fm graze-30cm=HIT@(%.1f,%.1f) graze-2cm=HIT@(%.1f,%.1f) +5cm=MISS +50cm=MISS) | "
                "cliff->smooth(7903m=%.3fm -> 7905m=%.3fm | E@22m=%.3fm W@22m=%.3fm E@8m=%.3fm 28m=MISS/MISS | "
                "oblique39km W=%.3fm@%.3fm[ctrl=%.3fm] E=%.3fm@%.3fm[ctrl=%.3fm]) (PASS)\n",
                ridgeHitEast7872,
                ridgeHitEast9856,
                worstCornerNorthErrorMeters,
                verticalPeakProbe.hitSurfaceHeightMeters,
                verticalPeakCurvedY,
                positiveGraze30cmProbe.hitEastMeters,
                positiveGraze30cmProbe.hitNorthMeters,
                positiveGraze2cmProbe.hitEastMeters,
                positiveGraze2cmProbe.hitNorthMeters,
                beforeEdgeCurvedY,
                afterEdgeCurvedY,
                eastward22mProbe.hitEastMeters,
                westward22mProbe.hitEastMeters,
                eastward8mProbe.hitEastMeters,
                unmirroredOblique39KilometersProbe.hitSurfaceHeightMeters,
                unmirroredOblique39KilometersProbe.hitEastMeters,
                unmirroredShortControlProbe.hitSurfaceHeightMeters,
                mirroredOblique39KilometersProbe.hitSurfaceHeightMeters,
                mirroredOblique39KilometersProbe.hitEastMeters,
                mirroredShortControlProbe.hitSurfaceHeightMeters
            );
        }

        boundaryEngine.shutdown();
        std::printf(
            "[test-gpu] #120 40km local-domain visibility gate: 39km(hud=%.3fm) 40km(hud=%.3fm) 40001m(rawGpu=%.3fm->hud=%.3fm) 41km(rawGpu=%.3fm->hud=%.3fm, teleportBlocked=1) corner40kmD3(E=%.1fm N=%.1fm hud=%.3fm) negBasinCorner(slant=%.1fm E=%.1fm N=%.1fm) undergroundExitRejected=1=PASS\n",
            reportedElevationAt39Kilometers,
            reportedElevationAt40Kilometers,
            probeAt40001Meters.hitSurfaceHeightMeters,
            reportedElevationAt40001Meters,
            probeAt41Kilometers.hitSurfaceHeightMeters,
            reportedElevationAt41Kilometers,
            reportCornerAt40000Meters.inspectedVoxelColumn.localEastMeters,
            reportCornerAt40000Meters.inspectedVoxelColumn.localNorthMeters,
            reportCornerAt40000Meters.inspectedVoxelColumn.continuousSurfaceHeightMeters,
            negativeCornerSlantMeters,
            reportNegativeCornerAt40000Meters.inspectedVoxelColumn.localEastMeters,
            reportNegativeCornerAt40000Meters.inspectedVoxelColumn.localNorthMeters
        );
    }

    return true;
}

} // namespace

bool verifyReplayAnchorAndPostJumpSync81And87(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyStaleOrbitalSurfaceEpoch220(graphicsDevice)) {
        return false;
    }
    return verifyHorizonFlow159(graphicsDevice) &&
           verifyMidReplayRedirectHistoricalAnchor81(graphicsDevice) &&
           verifyWalkingReanchorSyncsPostJumpPlanet87(graphicsDevice) &&
           verifyResetAndOrbitalJumpSameFrame91(graphicsDevice) &&
           verifyDerivedProbeHorizonAndFlightLimits120(graphicsDevice) &&
           verifyLongitudeSignConsistency138(graphicsDevice);
}

} // namespace derivean::application::test
