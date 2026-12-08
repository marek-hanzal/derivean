#include "clock/replay/BudgetedReplayScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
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

bool verifyProbeWireLayout(const render::device::GraphicsDevice& graphicsDevice) {
    // Regression D5 (#112 D3D12 RWByteAddressBuffer wire-layout contract):
    // Verify the probe header, the corners and center of the four collision height patches, and a
    // known slanted crosshair hit. The shoreline contract exercises the coarse liquid contact fields.
    // Distinct solid bedrock and liquid wave elevations distinguish the sampled locations.
    engine::world::SimulationWorldState wireWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(wireWorld, engine::camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine wireEngine;
    if (!wireEngine.initialize(graphicsDevice, wireWorld)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#112 D5): failed to initialize wire-layout engine\n");
        return false;
    }
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCells;
    if (!wireEngine.downloadActiveSurfaceStates(surfaceCells)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#112 D5): failed to download initial surface cells\n");
        wireEngine.shutdown();
        return false;
    }

    const float referenceFluidDepthMeters =
        static_cast<float>(wireWorld.planetConfiguration.referenceFluidDepthMeters);
    const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    const float domain0SpacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[0U];
    const float planetRadiusMeters = static_cast<float>(wireWorld.planetConfiguration.planetRadiusMeters);

    auto computeCurvatureDropMeters = [planetRadiusMeters](float eastMeters, float northMeters) noexcept -> float {
        const float distanceSquared = eastMeters * eastMeters + northMeters * northMeters;
        return (distanceSquared / (2.0f * planetRadiusMeters)) *
               (1.0f - distanceSquared / (12.0f * planetRadiusMeters * planetRadiusMeters));
    };

    // Populate Domain 0 with a smooth baseline molten surface (bedrock 0 m, depth 4.0 m -> surface 0 m,
    // solid obstacle -4.0 m) plus distinct corner spires for both the fine (+/-2 m) and coarse (+/-16 m)
    // patches, each with a unique solid bedrock height and unique liquid wave height, plus a +5.0 m solid
    // target terrace at North in [8, 12] m for the slanted crosshair ray.
    for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
        const float cellNorthMeters = (static_cast<float>(northCell) + 0.5f - 256.0f) * domain0SpacingMeters;
        for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
            const float cellEastMeters = (static_cast<float>(eastCell) + 0.5f - 256.0f) * domain0SpacingMeters;
            auto& cell = surfaceCells[static_cast<std::size_t>(northCell) * 512U + eastCell];
            cell.fluidDepthMeters = domain0ReferenceDepthMeters;
            cell.thermalColumnDepthMeters = referenceFluidDepthMeters;
            cell.bedrockElevationMeters = 0.0f;
            cell.solidFraction = 0.0f;
            cell.temperatureKelvin = 2110.0f;
            cell.depthRateMetersPerSecond = 0.35f;
            cell.momentumEastMetersSquaredPerSecond = 0.0f;
            cell.momentumNorthMetersSquaredPerSecond = 0.0f;

            if (cellNorthMeters >= 8.0f && cellNorthMeters <= 12.0f &&
                std::abs(cellEastMeters) <= 2.0f) {
                cell.bedrockElevationMeters = 5.0f;
                cell.solidFraction = 1.0f;
                cell.temperatureKelvin = 950.0f;
            }
        }
    }

    auto stampDomain0Column = [&](float targetEastMeters,
                                  float targetNorthMeters,
                                  float bedrockMeters,
                                  float liquidDepthMeters,
                                  float solidFractionValue) {
        const int eastIndex = std::clamp(
            static_cast<int>(std::floor((targetEastMeters + 32.0f) / domain0SpacingMeters)),
            0,
            511
        );
        const int northIndex = std::clamp(
            static_cast<int>(std::floor((targetNorthMeters + 32.0f) / domain0SpacingMeters)),
            0,
            511
        );
        auto& cell = surfaceCells[static_cast<std::size_t>(northIndex) * 512U + static_cast<std::size_t>(eastIndex)];
        cell.bedrockElevationMeters = bedrockMeters;
        cell.fluidDepthMeters = liquidDepthMeters;
        cell.solidFraction = solidFractionValue;
    };

    // Stamp distinct liquid/solid heights at the 4 extreme corners of the fine 32x32 patch (+/-1.9375 m)
    // and the 4 extreme corners of the coarse 32x32 patch ([-15.5, +15.5] m), with solid < surface so
    // all 4 patches hold distinct, unmistakable values at every corner index (0, 31, 992, 1023).
    stampDomain0Column(-1.9375f, -1.9375f, 1.25f, 5.25f, 0.0f); // fine SW: surf=2.50, solid=-2.75
    stampDomain0Column(+1.9375f, -1.9375f, 2.00f, 5.50f, 0.0f); // fine SE: surf=3.50, solid=-2.00
    stampDomain0Column(-1.9375f, +1.9375f, 2.75f, 5.75f, 0.0f); // fine NW: surf=4.50, solid=-1.25
    stampDomain0Column(+1.9375f, +1.9375f, 3.50f, 6.00f, 0.0f); // fine NE: surf=5.50, solid=-0.50

    stampDomain0Column(-15.50f, -15.50f, 10.00f, 6.00f, 0.0f); // coarse SW: surf=12.00, solid=6.00
    stampDomain0Column(+15.50f, -15.50f, 12.00f, 6.50f, 0.0f); // coarse SE: surf=14.50, solid=8.00
    stampDomain0Column(-15.50f, +15.50f, 14.00f, 7.00f, 0.0f); // coarse NW: surf=17.00, solid=10.00
    stampDomain0Column(+15.50f, +15.50f, 16.00f, 7.50f, 0.0f); // coarse NE: surf=19.50, solid=12.00

    if (!wireEngine.uploadSurfaceStatesBlocking(surfaceCells)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#112 D5): failed to upload synthetic wire-layout surface\n");
        wireEngine.shutdown();
        return false;
    }

    wireWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.0f, 0.0f};
    wireWorld.cameraState.surfaceYawRadians = 0.0f;
    wireWorld.cameraState.surfacePitchRadians = -0.22f;
    const engine::camera::CameraRay wireRay = engine::camera::computeCameraRayFromNormalizedScreen(
        wireWorld.cameraState, engine::camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
    );

    SDL_GPUCommandBuffer* wireCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    wireEngine.dispatchFrameSimulation(
        wireCommandBuffer, wireWorld, 0.0, wireRay.origin, wireRay.directionUnit, false
    );
    SDL_GPUFence* wireFence = SDL_SubmitGPUCommandBufferAndAcquireFence(wireCommandBuffer);
    wireEngine.trackSubmittedFence(wireFence, false, &wireWorld);
    wireEngine.pollCompletedReadbacks(wireWorld, true);

    const auto& wireProbe = wireWorld.latestSurfaceProbeResult;
    auto verifyHeightNear = [&](const char* label, float actual, float expected, float tolerance) -> bool {
        if (!std::isfinite(actual) || std::abs(actual - expected) > tolerance) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#112 D5 %s): actual=%.4f expected=%.4f tol=%.4f\n",
                label,
                actual,
                expected,
                tolerance
            );
            return false;
        }
        return true;
    };

    const bool wirePayloadOk =
        (wireProbe.hitFoundFlag > 0.5f) &&
        (wireProbe.patchValidFlag > 0.5f) &&
        verifyHeightNear("hitSurfaceHeight", wireProbe.hitSurfaceHeightMeters, 5.0f, 0.05f) &&
        verifyHeightNear("hitNorth", wireProbe.hitNorthMeters, 8.94f, 1.5f) &&
        verifyHeightNear("footSurfaceHeight", wireProbe.playerFootSurfaceHeightMeters, 0.0f, 0.01f) &&
        verifyHeightNear("footCenterSurfaceHeight", wireProbe.footCenterSurfaceHeightMeters, 0.0f, 0.01f) &&
        verifyHeightNear("footMobileDepth", wireProbe.footMobileFluidDepthMeters, domain0ReferenceDepthMeters, 0.01f) &&
        verifyHeightNear("footSurfaceRate", wireProbe.footSurfaceRateMetersPerSecond, 0.35f, 0.01f) &&
        verifyHeightNear("footTemperature", wireProbe.footTemperatureKelvin, 2110.0f, 0.5f) &&
        verifyHeightNear("patchCenterEast", wireProbe.patchCenterEastMeters, 0.0f, 0.001f) &&
        verifyHeightNear("patchCenterNorth", wireProbe.patchCenterNorthMeters, 0.0f, 0.001f) &&
        verifyHeightNear("fineSolid[0,0]", wireProbe.localSolidHeightPatch[0U], -2.75f - computeCurvatureDropMeters(-1.9375f, -1.9375f), 0.01f) &&
        verifyHeightNear("fineSolid[0,31]", wireProbe.localSolidHeightPatch[31U], -2.00f - computeCurvatureDropMeters(+1.9375f, -1.9375f), 0.01f) &&
        verifyHeightNear("fineSolid[31,0]", wireProbe.localSolidHeightPatch[31U * 32U], -1.25f - computeCurvatureDropMeters(-1.9375f, +1.9375f), 0.01f) &&
        verifyHeightNear("fineSolid[31,31]", wireProbe.localSolidHeightPatch[31U * 32U + 31U], -0.50f - computeCurvatureDropMeters(+1.9375f, +1.9375f), 0.01f) &&
        verifyHeightNear("fineSurface[0,0]", wireProbe.localSurfaceHeightPatch[0U], 2.50f - computeCurvatureDropMeters(-1.9375f, -1.9375f), 0.01f) &&
        verifyHeightNear("fineSurface[0,31]", wireProbe.localSurfaceHeightPatch[31U], 3.50f - computeCurvatureDropMeters(+1.9375f, -1.9375f), 0.01f) &&
        verifyHeightNear("fineSurface[31,0]", wireProbe.localSurfaceHeightPatch[31U * 32U], 4.50f - computeCurvatureDropMeters(-1.9375f, +1.9375f), 0.01f) &&
        verifyHeightNear("fineSurface[31,31]", wireProbe.localSurfaceHeightPatch[31U * 32U + 31U], 5.50f - computeCurvatureDropMeters(+1.9375f, +1.9375f), 0.01f) &&
        verifyHeightNear("coarseSolid[0,0]", wireProbe.coarseSolidHeightPatch[0U], 6.00f - computeCurvatureDropMeters(-15.50f, -15.50f), 0.02f) &&
        verifyHeightNear("coarseSolid[0,31]", wireProbe.coarseSolidHeightPatch[31U], 8.00f - computeCurvatureDropMeters(+15.50f, -15.50f), 0.02f) &&
        verifyHeightNear("coarseSolid[31,0]", wireProbe.coarseSolidHeightPatch[31U * 32U], 10.00f - computeCurvatureDropMeters(-15.50f, +15.50f), 0.02f) &&
        verifyHeightNear("coarseSolid[31,31]", wireProbe.coarseSolidHeightPatch[31U * 32U + 31U], 12.00f - computeCurvatureDropMeters(+15.50f, +15.50f), 0.02f) &&
        verifyHeightNear("coarseSurface[0,0]", wireProbe.coarseSurfaceHeightPatch[0U], 12.00f - computeCurvatureDropMeters(-15.50f, -15.50f), 0.02f) &&
        verifyHeightNear("coarseSurface[0,31]", wireProbe.coarseSurfaceHeightPatch[31U], 14.50f - computeCurvatureDropMeters(+15.50f, -15.50f), 0.02f) &&
        verifyHeightNear("coarseSurface[31,0]", wireProbe.coarseSurfaceHeightPatch[31U * 32U], 17.00f - computeCurvatureDropMeters(-15.50f, +15.50f), 0.02f) &&
        verifyHeightNear("coarseSurface[31,31]", wireProbe.coarseSurfaceHeightPatch[31U * 32U + 31U], 19.50f - computeCurvatureDropMeters(+15.50f, +15.50f), 0.02f);

    wireEngine.shutdown();
    if (!wirePayloadOk) {
        return false;
    }
    std::printf(
        "[test-gpu] #112 D5 RWByteAddressBuffer %zu B payload verified: header(hit=%.2f m, foot=%.2f m, rate=%.2f m/s, T=%.1f K) | fineSolid=[-2.75..%.2f] fineSurf=[2.50..%.2f] | coarseSolid=[6.00..%.2f] coarseSurf=[12.00..%.2f]\n",
        engine::gpu::kGpuSurfaceProbeGpuByteSize,
        wireProbe.hitSurfaceHeightMeters,
        wireProbe.playerFootSurfaceHeightMeters,
        wireProbe.footSurfaceRateMetersPerSecond,
        wireProbe.footTemperatureKelvin,
        wireProbe.localSolidHeightPatch[31U * 32U + 31U],
        wireProbe.localSurfaceHeightPatch[31U * 32U + 31U],
        wireProbe.coarseSolidHeightPatch[31U * 32U + 31U],
        wireProbe.coarseSurfaceHeightPatch[31U * 32U + 31U]
    );
    return true;
}

} // namespace derivean::application::test::replay_contract
