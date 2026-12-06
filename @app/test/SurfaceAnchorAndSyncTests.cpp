// Cohesive GPU contract tests for #81 (replay-owned historical anchor), #87 (epoch-synced reanchor), and #91 (same-frame reset+warp) (577 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <cmath>
#include <cstdio>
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
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    engine::world::landAtPlanetDirection(redirWorld, siteCDir);
    redirEngine.preparePendingSurfaceTransition(redirWorld);

    int guard = 0;
    while (redirEngine.isSurfaceTransitionInProgress() && guard < 200) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        redirEngine.dispatchFrameSimulation(cmd, redirWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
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
        while (warpWorld.pendingOrbitalWarpSeconds > 1.0e-6) {
            warpEngine.preparePendingSurfaceTransition(warpWorld);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            warpEngine.dispatchOrbitalTimeWarpBudget(cmd, warpWorld, 1.0 / 60.0, 8U);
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
        while (warpWorld.pendingOrbitalWarpSeconds > 1.0e-6) {
            warpEngine.preparePendingSurfaceTransition(warpWorld);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            warpEngine.dispatchOrbitalTimeWarpBudget(cmd, warpWorld, 1.0 / 60.0, 8U);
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
            combinedEngine.dispatchOrbitalTimeWarpBudget(cmd, combinedWorld, 1.0 / 60.0, 8U);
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
            while (world.pendingOrbitalWarpSeconds > 1.0e-6) {
                engine.preparePendingSurfaceTransition(world);
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                engine.dispatchOrbitalTimeWarpBudget(cmd, world, 1.0 / 60.0, 8U);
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
            engine.dispatchOrbitalTimeWarpBudget(cmd, world, 1.0 / 60.0, 8U);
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
                engine.dispatchOrbitalTimeWarpBudget(cmd, world, 1.0 / 60.0, 8U);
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
        outRemainingWarp = world.pendingOrbitalWarpSeconds;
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

} // namespace

bool verifyReplayAnchorAndPostJumpSync81And87(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyMidReplayRedirectHistoricalAnchor81(graphicsDevice) &&
           verifyWalkingReanchorSyncsPostJumpPlanet87(graphicsDevice) &&
           verifyResetAndOrbitalJumpSameFrame91(graphicsDevice);
}

} // namespace derivean::application::test
