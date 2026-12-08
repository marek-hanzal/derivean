// One neighboring-cell crossing tracks the same surface column and underlying crust across an anchor change (285 lines).
#include "interior/spatial/SpatialChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::spatial {

// 6. Regression (#93 review): Crossing SCVT cell boundaries (A: 250 m crust -> B: 50 km crust) via nearby
//    landing, evicted-journal replay, and walking reanchor must adopt cell B's authoritative geothermal flux.
bool verifySurfaceInteriorBoundary(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    const auto dirA = sphere::computeDirectionFromGeographicDegrees(0.0, 0.50);
    const auto dirB = sphere::computeDirectionFromGeographicDegrees(0.0, 0.55);

    auto buildTwoCrustWorld = [&](const math::Vector3Double& startDir) {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(93ULL);
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
        w.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        w.planetConfiguration.enableRadiativeCoolingToSpace = false;
        w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        w.planetConfiguration.interiorConfiguration.enableCrustalGrowth = false;
        w.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
        w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = 2250.0;
        w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 250.0;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);

        const std::uint32_t cellA = sphere::locateVoronoiCell(w.planetGrid, dirA);
        const std::uint32_t cellB = sphere::locateVoronoiCell(w.planetGrid, dirB);
        w.initialPlanetState.crustThicknessMeters[cellA] = 250.0;
        w.initialPlanetState.crustThicknessMeters[cellB] = 50000.0;
        w.currentPlanetState = w.initialPlanetState;
        w.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(w.planetGrid, startDir);
        w.isSimulationPaused = true;
        engine::world::switchActiveViewMode(w, engine::camera::ViewMode::SurfaceVoxels);
        return w;
    };

    auto readCenterD0TempDelta = [&](render::simulation::GpuSimulationEngine& eng, double& outDeltaK) -> bool {
        std::vector<engine::gpu::GpuSurfaceCellState> states;
        if (!eng.downloadActiveSurfaceStates(states)) {
            return false;
        }
        const auto& c = states[flatSurfaceIndex(0U, 256U, 256U)];
        const double exactTheta =
            (static_cast<double>(c.depthTemperatureProduct) + static_cast<double>(c.depthTemperatureProductLow)) /
            std::max(static_cast<double>(c.fluidDepthMeters), 1.0e-3);
        outDeltaK = exactTheta - 1200.0;
        return true;
    };

    // Path 1: Direct start in B (50 km crust) + 1y jump.
    double directDeltaK = 0.0;
    {
        engine::world::SimulationWorldState directWorld = buildTwoCrustWorld(dirB);
        render::simulation::GpuSimulationEngine directEngine;
        if (!directEngine.initialize(graphicsDevice, directWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            directEngine.dispatchRadiativeTimeJump(cmd, directWorld, interiorJulianYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool ok = readCenterD0TempDelta(directEngine, directDeltaK);
        directEngine.shutdown();
        if (!ok) {
            return false;
        }
    }

    // Path 2: Start in A (250 m crust) -> nearby landing in B (50 km crust) -> +1y jump.
    double nearbyDeltaK = 0.0;
    {
        engine::world::SimulationWorldState nearbyWorld = buildTwoCrustWorld(dirA);
        render::simulation::GpuSimulationEngine nearbyEngine;
        if (!nearbyEngine.initialize(graphicsDevice, nearbyWorld)) {
            return false;
        }
        engine::world::switchActiveViewMode(nearbyWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(nearbyWorld, dirB);
        nearbyEngine.preparePendingSurfaceTransition(nearbyWorld);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            nearbyEngine.dispatchRadiativeTimeJump(cmd, nearbyWorld, interiorJulianYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool ok = readCenterD0TempDelta(nearbyEngine, nearbyDeltaK);
        nearbyEngine.shutdown();
        if (!ok) {
            return false;
        }
    }

    // Path 3: Start in A -> nearby landing in B -> visit 5 distant sites (evicting B from 4-slot LRU cache) ->
    //         +1y jump while away -> return to B (reconstructing from origin + RecordedSurfaceShift replay).
    double evictedReplayDeltaK = 0.0;
    {
        engine::world::SimulationWorldState replayWorld = buildTwoCrustWorld(dirA);
        render::simulation::GpuSimulationEngine replayEngine;
        if (!replayEngine.initialize(graphicsDevice, replayWorld)) {
            return false;
        }
        engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(replayWorld, dirB);
        replayEngine.preparePendingSurfaceTransition(replayWorld);

        const double evictionLongitudes[5] = {45.0, 95.0, 145.0, -145.0, -95.0};
        for (double lonDeg : evictionLongitudes) {
            engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(
                replayWorld, sphere::computeDirectionFromGeographicDegrees(0.0, lonDeg)
            );
            replayEngine.preparePendingSurfaceTransition(replayWorld);
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            replayEngine.dispatchRadiativeTimeJump(cmd, replayWorld, interiorJulianYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(replayWorld, dirB);
        replayEngine.preparePendingSurfaceTransition(replayWorld);
        int guard = 0;
        while (replayEngine.isSurfaceTransitionInProgress() && guard < 64) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            replayEngine.dispatchFrameSimulation(
                cmd, replayWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            if (fence != nullptr) {
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            }
            replayEngine.trackSubmittedFence(fence, false);
            ++guard;
        }
        const bool ok = !replayEngine.isSurfaceTransitionInProgress() &&
                        readCenterD0TempDelta(replayEngine, evictedReplayDeltaK);
        replayEngine.shutdown();
        if (!ok) {
            std::fprintf(stderr, "[test-gpu] FAILED (#93 review Path 3 evictedReplay): guard=%d\n", guard);
            return false;
        }
    }

    // Path 4: Walking reanchor across the A -> B cell boundary, compared against direct landing at the exact walked anchor.
    double walkDeltaK = 0.0;
    double directAtWalkedAnchorDeltaK = 0.0;
    {
        // Find the exact east-west boundary between cellA and cellB on the equator by binary search.
        engine::world::SimulationWorldState probeWorld = buildTwoCrustWorld(dirA);
        const std::uint32_t cellA = sphere::locateVoronoiCell(probeWorld.planetGrid, dirA);
        const std::uint32_t cellB = sphere::locateVoronoiCell(probeWorld.planetGrid, dirB);
        double lonLow = 0.50;
        double lonHigh = 0.55;
        for (int iter = 0; iter < 30; ++iter) {
            const double lonMid = 0.5 * (lonLow + lonHigh);
            const std::uint32_t cellMid = sphere::locateVoronoiCell(
                probeWorld.planetGrid, sphere::computeDirectionFromGeographicDegrees(0.0, lonMid)
            );
            if (cellMid == cellA) {
                lonLow = lonMid;
            } else {
                lonHigh = lonMid;
            }
        }
        // Start in cellA right beside the Voronoi boundary and walk 8 m across it into cellB.
        const auto boundaryAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
            probeWorld.planetGrid, sphere::computeDirectionFromGeographicDegrees(0.0, lonLow)
        );
        const float walkStepEastMeters =
            (engine::voxel::advanceSurfaceAnchorByLocalMeters(
                 probeWorld.planetGrid, boundaryAnchor, 8.0, 0.0
             ).hostingPlanetCellIndex == cellB)
                ? 8.0f
                : -8.0f;
        engine::world::SimulationWorldState walkWorld =
            buildTwoCrustWorld(boundaryAnchor.anchorDirection);
        if (walkWorld.surfaceAnchor.hostingPlanetCellIndex != cellA) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 review Path 4 start): got cell %u expected cellA=%u (cellB=%u lonLow=%.8f)\n",
                walkWorld.surfaceAnchor.hostingPlanetCellIndex, cellA, cellB, lonLow
            );
            return false;
        }
        render::simulation::GpuSimulationEngine walkEngine;
        if (!walkEngine.initialize(graphicsDevice, walkWorld)) {
            return false;
        }
        engine::world::moveSurfaceCameraAndReanchor(walkWorld, walkStepEastMeters, 0.0f, 0.0f);
        if (walkWorld.surfaceAnchor.hostingPlanetCellIndex != cellB) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 review Path 4 walk): after 8m east got cell %u expected cellB=%u (cellA=%u lon=%.8f)\n",
                walkWorld.surfaceAnchor.hostingPlanetCellIndex, cellB, cellA, walkWorld.surfaceAnchor.longitudeDegrees
            );
            walkEngine.shutdown();
            return false;
        }
        const math::Vector3Double walkedDirection = walkWorld.surfaceAnchor.anchorDirection;
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            walkEngine.dispatchFrameSimulation(
                cmd, walkWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            walkEngine.dispatchRadiativeTimeJump(cmd, walkWorld, interiorJulianYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool walkOk = readCenterD0TempDelta(walkEngine, walkDeltaK);
        walkEngine.shutdown();
        if (!walkOk) {
            return false;
        }

        engine::world::SimulationWorldState directWalkedWorld = buildTwoCrustWorld(walkedDirection);
        render::simulation::GpuSimulationEngine directWalkedEngine;
        if (!directWalkedEngine.initialize(graphicsDevice, directWalkedWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            directWalkedEngine.dispatchRadiativeTimeJump(cmd, directWalkedWorld, interiorJulianYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool directWalkedOk = readCenterD0TempDelta(directWalkedEngine, directAtWalkedAnchorDeltaK);
        directWalkedEngine.shutdown();
        if (!directWalkedOk) {
            return false;
        }
    }

    std::printf(
        "[test-gpu] #93 review boundary crossing (+1y): B(direct=+%.9f nearby=+%.9f evictedReplay=+%.9f K) | walked(direct=+%.9f walk=+%.9f K)\n",
        directDeltaK, nearbyDeltaK, evictedReplayDeltaK, directAtWalkedAnchorDeltaK, walkDeltaK
    );
    if (directDeltaK <= 1.0e-4 || directDeltaK >= 2.0e-3 ||
        std::abs(nearbyDeltaK - directDeltaK) > 1.0e-6 ||
        std::abs(evictedReplayDeltaK - directDeltaK) > 1.0e-6 ||
        std::abs(walkDeltaK - directAtWalkedAnchorDeltaK) > 1.0e-6) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#93 review boundary crossing): direct=%.9f nearby=%.9f replay=%.9f walk=%.9f directWalked=%.9f\n",
            directDeltaK, nearbyDeltaK, evictedReplayDeltaK, walkDeltaK, directAtWalkedAnchorDeltaK
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::spatial
