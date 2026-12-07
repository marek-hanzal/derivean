#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyHudPreservesReanchoredCollisionProbe(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    constexpr float startEastMeters = 3.95f;
    constexpr float wallEastMeters = 4.875f;
    constexpr float wallHeightMeters = 30.0f;
    constexpr float flightHeightAboveGroundMeters = 16.0f;
    constexpr float positionToleranceMeters = 0.001f;

    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.isWalkModeEnabled = false;
    worldState.cameraState.surfaceYawRadians = 0.0f;
    worldState.cameraState.surfacePitchRadians = 0.0f;
    worldState.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    std::vector<gpu::GpuSurfaceCellState> surfaceStates(gpu::gpuSurfaceTotalCellCount);
    gpu::GpuSurfaceCellState rock{};
    constexpr auto rockMaterial = simulation::material::MaterialIdentifier::Basalt;
    rock.temperatureKelvin = 320.0f;
    rock.solidFraction = 1.0f;
    rock.thermalColumnDepthMeters = static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);
    rock.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(rockMaterial));
    rock.thermodynamicMaterialIndex = rock.gpuMaterialIndex;
    const float specificEnthalpy = static_cast<float>(
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(rock.temperatureKelvin, rockMaterial)
    );
    for (std::uint32_t domain = 0U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        rock.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
        rock.depthTemperatureProduct = rock.fluidDepthMeters * specificEnthalpy;
        std::fill_n(surfaceStates.begin() + flatSurfaceIndex(domain, 0, 0), gpu::gpuSurfaceCellsPerDomain, rock);
    }
    constexpr std::uint32_t wallColumn = gpu::gpuSurfaceDomainHalfDimension +
        static_cast<std::uint32_t>(wallEastMeters / gpu::gpuSurfaceDomainSpacingMeters[0]);
    for (std::uint32_t north = 0U; north < gpu::gpuSurfaceDomainDimension; ++north) {
        for (std::uint32_t east = wallColumn; east < gpu::gpuSurfaceDomainDimension; ++east) {
            surfaceStates[flatSurfaceIndex(0, east, north)].bedrockElevationMeters = wallHeightMeters;
        }
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
        return false;
    }
    worldState.cameraState.surfacePositionMeters = {
        startEastMeters, flightHeightAboveGroundMeters + worldState.cameraState.eyeHeightAboveSurfaceMeters, 0.0f,
    };

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#221 acquire probe command): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.dispatchFrameSimulation(
        commandBuffer, worldState, 0.0, worldState.cameraState.surfacePositionMeters, {0.0f, -1.0f, 0.0f}, false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    if (fence == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#221 submit probe command): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);

    // Follow the desktop order. Poll the GPU, move across the anchor threshold, and assemble the HUD
    // while the render engine still has a probe from the previous anchor.
    const auto& readback = simulationEngine.latestProbeResult();
    const auto initialAnchorGeneration = worldState.surfaceAnchorGeneration;
    const float startEyeHeightMeters = worldState.cameraState.surfacePositionMeters.y;
    player::PlayerLocomotionCommand flyEast{};
    flyEast.rightInput = 1.0f;
    player::stepPlayerLocomotion(worldState, flyEast, world::kCanonicalMicroStepSeconds);
    const auto shiftedEastMeters = static_cast<float>(worldState.pendingGpuShiftEastMeters);
    const float patchEastBeforeHud = worldState.latestSurfaceProbeResult.patchCenterEastMeters;
    if (readback.patchValidFlag <= 0.5f || !readback.hasRayMetadata ||
        readback.probeAnchorGeneration != initialAnchorGeneration ||
        worldState.surfaceAnchorGeneration != initialAnchorGeneration + 1U ||
        !(std::abs(shiftedEastMeters - 4.125f) < positionToleranceMeters) ||
        !(std::abs(readback.patchCenterEastMeters - startEastMeters) < positionToleranceMeters) ||
        !(std::abs(patchEastBeforeHud - (startEastMeters - shiftedEastMeters)) < positionToleranceMeters)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#221 setup): raw patch E=%.3f rebased E=%.3f shift=%.3f "
            "eye=%.3f ground=%.3f speed=%.3f\n",
            readback.patchCenterEastMeters, patchEastBeforeHud, shiftedEastMeters, startEyeHeightMeters,
            readback.playerFootSurfaceHeightMeters, worldState.cameraState.surfaceMoveSpeedMetersPerSecond);
        return false;
    }

    const auto report = world::buildFrameDiagnosticReport(worldState, readback, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
    const float patchEastAfterHud = worldState.latestSurfaceProbeResult.patchCenterEastMeters;
    const float eastBeforeWallAttempt = worldState.cameraState.surfacePositionMeters.x;
    worldState.cameraState.surfaceMoveSpeedMetersPerSecond = 180.0f;
    player::stepPlayerLocomotion(worldState, flyEast, world::kCanonicalMicroStepSeconds);
    const float finalEastMeters = worldState.cameraState.surfacePositionMeters.x +
        static_cast<float>(worldState.pendingGpuShiftEastMeters);
    if (report.activeViewMode != camera::ViewMode::SurfaceVoxels ||
        patchEastAfterHud != patchEastBeforeHud ||
        finalEastMeters <= eastBeforeWallAttempt + shiftedEastMeters || finalEastMeters >= wallEastMeters) {
        std::fprintf(stderr, "[test-gpu] FAILED (#221 HUD after reanchor): raw patch E=%.3f rebased E=%.3f "
            "after HUD E=%.3f final world E=%.3f wall E=%.3f\n",
            readback.patchCenterEastMeters, patchEastBeforeHud, patchEastAfterHud, finalEastMeters, wallEastMeters);
        return false;
    }
    std::printf("[test-gpu] #221 HUD preserves patch E=%.3f m and Fly stops at world E=%.3f m before wall E=%.3f m\n",
        patchEastAfterHud, finalEastMeters, wallEastMeters);
    return true;
}

} // namespace derivean::application::test
