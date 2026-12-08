#include "clock/replay/BudgetedReplayScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

namespace {

bool verifyMatchesLiveSurfaceProbe(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& targetEngine,
    engine::world::SimulationWorldState& targetWorld,
    const char* stageLabel,
    double minimumExpectedFootHeightMeters,
    bool checkMinimumFootHeight
) {
    const double publishedFootMeters =
        static_cast<double>(targetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters);
    const std::uint64_t publishedGeneration = targetWorld.latestSurfaceProbeResult.probeAnchorGeneration;
    const double publishedCameraY = static_cast<double>(targetWorld.cameraState.surfacePositionMeters.y);
    const double expectedCameraY =
        publishedFootMeters + static_cast<double>(targetWorld.cameraState.eyeHeightAboveSurfaceMeters);

    // Dispatch one real paused frame running SurfaceProbe.comp.slang on the unchanged GPU surface
    // and harvest its readback via trackSubmittedFence + pollCompletedReadbacks.
    SDL_GPUCommandBuffer* probeCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    targetEngine.dispatchFrameSimulation(
        probeCommandBuffer,
        targetWorld,
        0.0,
        targetWorld.cameraState.surfacePositionMeters,
        glm::vec3{0.0f, -1.0f, 0.0f},
        false
    );
    SDL_GPUFence* probeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(probeCommandBuffer);
    if (probeFence != nullptr) {
        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &probeFence, 1U);
    }
    targetEngine.trackSubmittedFence(probeFence, false);
    targetEngine.pollCompletedReadbacks(targetWorld, true);

    const double liveProbeFootMeters =
        static_cast<double>(targetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters);
    if (publishedGeneration != targetWorld.surfaceAnchorGeneration ||
        std::abs(publishedFootMeters - liveProbeFootMeters) > 1.0e-5 ||
        std::abs(publishedCameraY - expectedCameraY) > 1.0e-5 ||
        (checkMinimumFootHeight && publishedFootMeters < minimumExpectedFootHeightMeters - 1.0e-4)) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#112 P1 %s): publishedFoot=%.6f m, liveGpuProbe=%.6f m, camY=%.6f m (exp %.6f m), gen=%llu (exp %llu)\n",
            stageLabel,
            publishedFootMeters,
            liveProbeFootMeters,
            publishedCameraY,
            expectedCameraY,
            static_cast<unsigned long long>(publishedGeneration),
            static_cast<unsigned long long>(targetWorld.surfaceAnchorGeneration)
        );
        return false;
    }
    return true;
}

} // namespace

bool verifyArrivalGroundProbe(const render::device::GraphicsDevice& graphicsDevice) {
    // D1: Cold 1000 K startup and fresh antipodal landing (Path D).
    engine::world::SimulationWorldState coldWorld = engine::world::createInitialSimulationWorld(42ULL);
    coldWorld.planetConfiguration.initialMeanTemperatureKelvin = 1000.0;
    coldWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    coldWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
        coldWorld.planetGrid, coldWorld.planetConfiguration
    );
    coldWorld.currentPlanetState = coldWorld.initialPlanetState;
    coldWorld.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
        coldWorld.planetGrid, coldWorld.planetConfiguration, coldWorld.initialPlanetState
    );
    coldWorld.isSimulationPaused = true;

    render::simulation::GpuSimulationEngine coldEngine;
    if (!coldEngine.initialize(graphicsDevice, coldWorld)) {
        return false;
    }
    if (!verifyMatchesLiveSurfaceProbe(graphicsDevice, coldEngine, coldWorld, "startup", 0.0, false)) {
        coldEngine.shutdown();
        return false;
    }

    const auto antipodeDir = derivean::simulation::math::scaleVector(coldWorld.surfaceAnchor.anchorDirection, -1.0);
    engine::world::switchActiveViewMode(coldWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(coldWorld, antipodeDir);
    coldEngine.preparePendingSurfaceTransition(coldWorld);
    if (!verifyMatchesLiveSurfaceProbe(graphicsDevice, coldEngine, coldWorld, "fresh-antipodal-landing", 0.0, false)) {
        coldEngine.shutdown();
        return false;
    }
    coldEngine.shutdown();

    // D2 (#112 P1 exact review repro): 4.0 m vertical step on the edge at local origin in Domain 0.
    // Old 4-cell CPU bilinear average published 2.000000 m while SurfaceProbe.comp returned 4.000000 m.
    // Verify BOTH Path A hot-cache return (0 steps) AND multi-frame replay arrival (10 steps).
    engine::world::SimulationWorldState stepWorld = engine::world::createInitialSimulationWorld(42ULL);
    stepWorld.planetConfiguration.initialMeanTemperatureKelvin = 1000.0;
    stepWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    stepWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
        stepWorld.planetGrid, stepWorld.planetConfiguration
    );
    stepWorld.currentPlanetState = stepWorld.initialPlanetState;
    stepWorld.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
        stepWorld.planetGrid, stepWorld.planetConfiguration, stepWorld.initialPlanetState
    );
    stepWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine stepEngine;
    if (!stepEngine.initialize(graphicsDevice, stepWorld)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> stepCells;
    if (!stepEngine.downloadActiveSurfaceStates(stepCells)) {
        stepEngine.shutdown();
        return false;
    }
    const float domain0RefDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    const float planetRefDepth = static_cast<float>(stepWorld.planetConfiguration.referenceFluidDepthMeters);
    for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
        for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
            auto& cell = stepCells[flatSurfaceIndex(0U, east, north)];
            cell.bedrockElevationMeters = (east >= 256U) ? 4.0f : 0.0f;
            cell.fluidDepthMeters = domain0RefDepth;
            cell.thermalColumnDepthMeters = planetRefDepth;
            cell.solidFraction = 1.0f;
        }
    }
    if (!stepEngine.uploadSurfaceStatesBlocking(stepCells)) {
        stepEngine.shutdown();
        return false;
    }

    const auto siteADirection = stepWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);

    // Land on antipode (saving the 4 m step site into hot RAM cache A) and immediately return to Site A (Path A).
    engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(stepWorld, siteBDirection);
    stepEngine.preparePendingSurfaceTransition(stepWorld);

    engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(stepWorld, siteADirection);
    stepEngine.preparePendingSurfaceTransition(stepWorld);

    std::vector<engine::gpu::GpuSurfaceCellState> restoredStepCells;
    if (stepWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
        !stepEngine.downloadActiveSurfaceStates(restoredStepCells) ||
        std::memcmp(
            stepCells.data(),
            restoredStepCells.data(),
            stepCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#112 P1 4 m step Path A): surface cells diverged on hot-cache return!\n");
        stepEngine.shutdown();
        return false;
    }
    if (!verifyMatchesLiveSurfaceProbe(graphicsDevice, stepEngine, stepWorld, "4m-step-pathA-return", 4.0, true)) {
        stepEngine.shutdown();
        return false;
    }

    // Now land on antipode, advance 10 live steps while away so returning to Site A runs multi-frame replay,
    // pause, drain replay to completion, and verify arrival probe parity against live SurfaceProbe.comp.
    engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(stepWorld, siteBDirection);
    stepEngine.preparePendingSurfaceTransition(stepWorld);
    stepWorld.isSimulationPaused = false;
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, stepEngine, stepWorld, 0.016);
    }
    stepWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(stepWorld, siteADirection);
    stepEngine.preparePendingSurfaceTransition(stepWorld);
    int safetyFrames = 0;
    while (stepEngine.isSurfaceTransitionInProgress() && safetyFrames < 40) {
        stepEngineDesktopOrder(graphicsDevice, stepEngine, stepWorld, 0.0);
        safetyFrames += 1;
    }
    if (stepEngine.isSurfaceTransitionInProgress() ||
        stepWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        std::fprintf(stderr, "[test-gpu] FAILED (#112 P1 4 m step multi-frame replay): replay did not enter SurfaceVoxels!\n");
        stepEngine.shutdown();
        return false;
    }
    if (!verifyMatchesLiveSurfaceProbe(graphicsDevice, stepEngine, stepWorld, "4m-step-multiframe-replay", 3.9, true)) {
        stepEngine.shutdown();
        return false;
    }
    stepEngine.shutdown();
    return true;
}

} // namespace derivean::application::test::replay_contract
