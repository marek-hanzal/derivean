#include "clock/replay/BudgetedReplayScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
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
#include "player/fn/StepPlayerLocomotion.hpp"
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

bool verifyArrivalTeleportProbe(const render::device::GraphicsDevice& graphicsDevice) {
    // D3 (#112 P2 Finding 2): Immediately after hot-cache landing on the 4.0 m D0 step (before any
    // crosshair GPU readback), the vertical nadir origin-foot probe must publish foot/collision height
    // separately from crosshair hits:
    //   (a) HUD inspection looking at the sky (and on frame 0 before crosshair readback) reports NO hit.
    //   (b) Shift+Click before the first crosshair readback does NOT consume/reject the 0 m nadir hit;
    //       instead it queues pendingCrosshairTeleport and teleports accurately once the real GPU ray lands.
    engine::world::SimulationWorldState crosshairWorld = engine::world::createInitialSimulationWorld(42ULL);
    crosshairWorld.planetConfiguration.initialMeanTemperatureKelvin = 1000.0;
    crosshairWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    crosshairWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
        crosshairWorld.planetGrid, crosshairWorld.planetConfiguration
    );
    crosshairWorld.currentPlanetState = crosshairWorld.initialPlanetState;
    crosshairWorld.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
        crosshairWorld.planetGrid, crosshairWorld.planetConfiguration, crosshairWorld.initialPlanetState
    );
    crosshairWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(crosshairWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine crosshairEngine;
    if (!crosshairEngine.initialize(graphicsDevice, crosshairWorld)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> stepSurfaceCells;
    if (!crosshairEngine.downloadActiveSurfaceStates(stepSurfaceCells)) {
        crosshairEngine.shutdown();
        return false;
    }
    const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    const float planetReferenceDepthMeters =
        static_cast<float>(crosshairWorld.planetConfiguration.referenceFluidDepthMeters);
    for (std::uint32_t northCell = 0U; northCell < engine::gpu::gpuSurfaceDomainDimension; ++northCell) {
        for (std::uint32_t eastCell = 0U; eastCell < engine::gpu::gpuSurfaceDomainDimension; ++eastCell) {
            auto& cell = stepSurfaceCells[flatSurfaceIndex(0U, eastCell, northCell)];
            cell.bedrockElevationMeters = (eastCell >= 256U) ? 4.0f : 0.0f;
            cell.fluidDepthMeters = domain0ReferenceDepthMeters;
            cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
            cell.solidFraction = 1.0f;
        }
    }
    if (!crosshairEngine.uploadSurfaceStatesBlocking(stepSurfaceCells)) {
        crosshairEngine.shutdown();
        return false;
    }

    const auto landingSiteDirection = crosshairWorld.surfaceAnchor.anchorDirection;
    const auto antipodalDirection = derivean::simulation::math::scaleVector(landingSiteDirection, -1.0);
    auto returnToStepSiteFromHotCache = [&]() -> bool {
        engine::world::switchActiveViewMode(crosshairWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(crosshairWorld, antipodalDirection);
        crosshairEngine.preparePendingSurfaceTransition(crosshairWorld);
        engine::world::switchActiveViewMode(crosshairWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(crosshairWorld, landingSiteDirection);
        crosshairEngine.preparePendingSurfaceTransition(crosshairWorld);
        return crosshairWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
    };

    if (!returnToStepSiteFromHotCache()) {
        crosshairEngine.shutdown();
        return false;
    }

    // Frame 0 right after landing (before any crosshair GPU readback):
    // Collision foot height must be authoritative 4.0 m, while crosshair sample is explicitly absent.
    const auto arrivalProbe = crosshairEngine.latestProbeResult();
    if (std::abs(arrivalProbe.playerFootSurfaceHeightMeters - 4.0f) > 1.0e-4f ||
        arrivalProbe.patchValidFlag < 0.5f ||
        arrivalProbe.hasCrosshairRaySample ||
        arrivalProbe.hasRayMetadata ||
        arrivalProbe.hitFoundFlag >= 0.5f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#112 P2 arrival probe separation): foot=%.4f patchValid=%.1f hasCrosshair=%d hasRay=%d hit=%.1f\n",
            arrivalProbe.playerFootSurfaceHeightMeters,
            arrivalProbe.patchValidFlag,
            arrivalProbe.hasCrosshairRaySample ? 1 : 0,
            arrivalProbe.hasRayMetadata ? 1 : 0,
            arrivalProbe.hitFoundFlag
        );
        crosshairEngine.shutdown();
        return false;
    }

    // Check HUD when looking into the sky BEFORE any crosshair GPU readback: must report NO hit!
    crosshairWorld.cameraState.surfacePitchRadians = 0.5f;
    const auto skyReportBeforeCrosshairProbe = engine::world::buildFrameDiagnosticReport(
        crosshairWorld, crosshairEngine.latestProbeResult(), 16.0f / 10.0f, 0.5f, 0.5f, 60.0
    );
    // Dispatch and harvest the real sky crosshair GPU probe and confirm HUD still reports NO hit.
    {
        const auto skyRay = engine::player::resolveSurfaceProbeRayForFrame(crosshairWorld, 16.0f / 10.0f);
        SDL_GPUCommandBuffer* skyCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        crosshairEngine.dispatchFrameSimulation(
            skyCommandBuffer, crosshairWorld, 0.0, skyRay.origin, skyRay.directionUnit, false
        );
        SDL_GPUFence* skyFence = SDL_SubmitGPUCommandBufferAndAcquireFence(skyCommandBuffer);
        crosshairEngine.trackSubmittedFence(skyFence, false);
        crosshairEngine.pollCompletedReadbacks(crosshairWorld, true);
    }
    const auto skyReportAfterCrosshairProbe = engine::world::buildFrameDiagnosticReport(
        crosshairWorld, crosshairEngine.latestProbeResult(), 16.0f / 10.0f, 0.5f, 0.5f, 60.0
    );
    if (skyReportBeforeCrosshairProbe.inspectedVoxelColumn.hasValidHit ||
        skyReportAfterCrosshairProbe.inspectedVoxelColumn.hasValidHit ||
        !crosshairEngine.latestProbeResult().hasCrosshairRaySample ||
        crosshairEngine.latestProbeResult().hitFoundFlag >= 0.5f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#112 P2 sky HUD after landing): beforeHit=%d afterHit=%d probeCrosshair=%d probeHit=%.1f\n",
            skyReportBeforeCrosshairProbe.inspectedVoxelColumn.hasValidHit ? 1 : 0,
            skyReportAfterCrosshairProbe.inspectedVoxelColumn.hasValidHit ? 1 : 0,
            crosshairEngine.latestProbeResult().hasCrosshairRaySample ? 1 : 0,
            crosshairEngine.latestProbeResult().hitFoundFlag
        );
        crosshairEngine.shutdown();
        return false;
    }

    // Return fresh from hot cache at default landing pitch (-0.14 rad aiming North across the 4 m step).
    if (!returnToStepSiteFromHotCache()) {
        crosshairEngine.shutdown();
        return false;
    }
    const auto frameZeroReport = engine::world::buildFrameDiagnosticReport(
        crosshairWorld, crosshairEngine.latestProbeResult(), 16.0f / 10.0f, 0.5f, 0.5f, 60.0
    );
    const auto anchorBeforeTeleport = crosshairWorld.surfaceAnchor;
    const bool immediateTeleportExecuted = engine::player::teleportPlayerToCrosshairTarget(crosshairWorld);
    if (frameZeroReport.inspectedVoxelColumn.hasValidHit ||
        immediateTeleportExecuted ||
        !crosshairWorld.pendingCrosshairTeleport) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#112 P2 pre-readback click): frameZeroHit=%d immediate=%d queued=%d\n",
            frameZeroReport.inspectedVoxelColumn.hasValidHit ? 1 : 0,
            immediateTeleportExecuted ? 1 : 0,
            crosshairWorld.pendingCrosshairTeleport ? 1 : 0
        );
        crosshairEngine.shutdown();
        return false;
    }

    // Dispatch and poll the real crosshair GPU probe for the queued Shift+Click ray; teleport must complete!
    {
        const auto clickRay = engine::player::resolveSurfaceProbeRayForFrame(crosshairWorld, 16.0f / 10.0f);
        SDL_GPUCommandBuffer* clickCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        crosshairEngine.dispatchFrameSimulation(
            clickCommandBuffer, crosshairWorld, 0.0, clickRay.origin, clickRay.directionUnit, false
        );
        SDL_GPUFence* clickFence = SDL_SubmitGPUCommandBufferAndAcquireFence(clickCommandBuffer);
        crosshairEngine.trackSubmittedFence(clickFence, false);
        crosshairEngine.pollCompletedReadbacks(crosshairWorld, true);
    }
    const auto crosshairProbeAfterReadback = crosshairEngine.latestProbeResult();
    const double teleportArcMeters =
        std::acos(std::clamp(
            derivean::simulation::math::computeDotProduct(
                anchorBeforeTeleport.anchorDirection,
                crosshairWorld.surfaceAnchor.anchorDirection
            ),
            -1.0,
            1.0
        )) *
        crosshairWorld.planetConfiguration.planetRadiusMeters;
    const double totalNorthTravelMeters =
        teleportArcMeters + static_cast<double>(-crosshairWorld.cameraState.surfacePositionMeters.z);
    crosshairEngine.shutdown();
    if (!crosshairProbeAfterReadback.hasCrosshairRaySample ||
        !crosshairProbeAfterReadback.hasRayMetadata ||
        crosshairProbeAfterReadback.hitFoundFlag < 0.5f ||
        crosshairProbeAfterReadback.hitNorthMeters < 5.0f ||
        crosshairWorld.pendingCrosshairTeleport ||
        totalNorthTravelMeters < 5.0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#112 P2 queued teleport completion): hasCrosshair=%d hit=%.1f hitNorth=%.3f pending=%d travel=%.3f m\n",
            crosshairProbeAfterReadback.hasCrosshairRaySample ? 1 : 0,
            crosshairProbeAfterReadback.hitFoundFlag,
            crosshairProbeAfterReadback.hitNorthMeters,
            crosshairWorld.pendingCrosshairTeleport ? 1 : 0,
            totalNorthTravelMeters
        );
        return false;
    }
    std::printf(
        "[test-gpu] #112 P2 Finding 2 (crosshair separation): skyFrame0=0 | clickQueued=1 -> gpuHitNorth=%.3f m -> teleport=%.3f m\n",
        crosshairProbeAfterReadback.hitNorthMeters,
        totalNorthTravelMeters
    );
    return true;
}

} // namespace derivean::application::test::replay_contract
