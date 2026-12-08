#include "surface/horizon/FreshHorizonTravelSamplingTests.hpp"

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

bool verifyFreshHorizonTravelSampling(const render::device::GraphicsDevice& graphicsDevice) {
    // Part 1 (#107 review finding 2 + cell 39780 probe check): immediately at t=0 on seed 42,
    // verify bedrock == 0 m (never conflated with fluid elevation offset), spatially varying
    // thermalColumnDepthMeters matches exact Delaunay fluidDepthMeters across D3, and Walk/Fly crosshair hits work.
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
    return true;
}

} // namespace derivean::application::test::surface::horizon
