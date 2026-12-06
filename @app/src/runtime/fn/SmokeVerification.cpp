#include "runtime/fn/SmokeVerification.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "globe/fn/BuildPlanetGlobeMesh.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "voxel/fn/BuildVoxelPatchMesh.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL.h>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::application::runtime {

int runHeadlessSmokeVerification() {
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[smoke] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* hiddenWindow = SDL_CreateWindow("DeRivean Smoke", 640, 360, SDL_WINDOW_HIDDEN);
    if (hiddenWindow == nullptr) {
        std::fprintf(stderr, "[smoke] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(hiddenWindow)) {
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    render::world::WorldRenderer worldRenderer;
    if (!worldRenderer.initialize(graphicsDevice)) {
        graphicsDevice.shutdown();
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, 640U, 360U, 1.0f)) {
        worldRenderer.shutdown();
        graphicsDevice.shutdown();
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);
    // Benchmark in landed SurfaceVoxels view so averageMeshMilliseconds measures the full 16-ring planet-to-horizon mesh.
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    double averageSimulationMilliseconds = 0.0;
    double averageMeshMilliseconds = 0.0;
    constexpr int benchmarkStepCount = 60;
    for (int stepIndex = 0; stepIndex < benchmarkStepCount; ++stepIndex) {
        engine::world::stepSimulationWorld(worldState, 0.016);
        averageSimulationMilliseconds += worldState.lastSimulationStepMilliseconds;
        averageMeshMilliseconds += worldState.lastMeshBuildMilliseconds;
    }
    // Exercise continuous walking and spherical re-anchoring across multiple meters on the planet.
    const double initialLatitude = worldState.surfaceAnchor.latitudeDegrees;
    for (int walkStep = 0; walkStep < 20; ++walkStep) {
        engine::world::moveSurfaceCameraAndReanchor(worldState, 0.25f, 0.35f, 0.0f);
    }
    const bool walkMovedOnSphere = std::abs(worldState.surfaceAnchor.latitudeDegrees - initialLatitude) > 1.0e-6;
    averageSimulationMilliseconds /= static_cast<double>(benchmarkStepCount);
    averageMeshMilliseconds /= static_cast<double>(benchmarkStepCount);

    SDL_GPUTextureCreateInfo colorTargetInfo{};
    colorTargetInfo.type = SDL_GPU_TEXTURETYPE_2D;
    colorTargetInfo.format = graphicsDevice.swapchainFormat();
    colorTargetInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorTargetInfo.width = 640U;
    colorTargetInfo.height = 360U;
    colorTargetInfo.layer_count_or_depth = 1U;
    colorTargetInfo.num_levels = 1U;
    colorTargetInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTexture* offscreenColor = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorTargetInfo);
    graphicsDevice.ensureDepthTargetSize(640U, 360U);

    bool renderSucceeded = (offscreenColor != nullptr);
    const engine::camera::ViewMode modesToTest[2] = {
        engine::camera::ViewMode::SurfaceVoxels,
        engine::camera::ViewMode::OrbitalGlobe,
    };

    for (const engine::camera::ViewMode testMode : modesToTest) {
        if (!renderSucceeded) {
            break;
        }
        worldState.activeViewMode = testMode;
        if (testMode == engine::camera::ViewMode::SurfaceVoxels) {
            engine::voxel::buildPlanetSurfaceRingsMesh(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.planetState,
                worldState.localVoxelPatch,
                worldState.surfaceAnchor,
                worldState.surfaceVoxelMesh
            );
        } else {
            engine::globe::buildPlanetGlobeMesh(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.planetState,
                worldState.surfaceAnchor,
                worldState.orbitalGlobeMesh
            );
        }

        const engine::world::FrameDiagnosticReport report =
            engine::world::inspectSimulationWorld(worldState, 640.0f / 360.0f, 0.5f, 0.5f, 60.0);
        diagnosticHud.updateTelemetry(report);

        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const auto& activeMesh = (testMode == engine::camera::ViewMode::SurfaceVoxels)
            ? worldState.surfaceVoxelMesh
            : worldState.orbitalGlobeMesh;
        renderSucceeded = worldRenderer.uploadSurfaceMesh(commandBuffer, activeMesh);
        const glm::mat4 projectionMatrix =
            engine::camera::computeReversedZProjectionMatrix(worldState.cameraState.verticalFieldOfViewRadians, 640.0f / 360.0f, 0.08f, 400000.0f);
        const glm::mat4 viewMatrix = engine::camera::computeCameraViewMatrix(worldState.cameraState, testMode);
        worldRenderer.drawSurfaceMesh(
            commandBuffer,
            offscreenColor,
            graphicsDevice.depthTexture(),
            projectionMatrix * viewMatrix,
            testMode,
            worldState.activeRenderMode,
            testMode == engine::camera::ViewMode::SurfaceVoxels ? 0.6f : 45.0f,
            testMode == engine::camera::ViewMode::SurfaceVoxels ? 1.0f : 1.5f,
            glm::normalize(glm::vec3{0.4f, 0.85f, 0.35f})
        );
        diagnosticHud.renderOverlay(commandBuffer, offscreenColor);
        SDL_SubmitGPUCommandBuffer(commandBuffer);
    }

    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    if (offscreenColor != nullptr) {
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), offscreenColor);
    }

    const engine::world::FrameDiagnosticReport finalReport =
        engine::world::inspectSimulationWorld(worldState, 640.0f / 360.0f, 0.5f, 0.5f, 60.0);

    const bool conservationHealthy =
        walkMovedOnSphere &&
        std::abs(finalReport.planetDiagnostics.relativeMassDrift) < 1.0e-12 &&
        std::abs(finalReport.planetDiagnostics.relativeThermalEnergyDrift) < 1.0e-12 &&
        std::abs(finalReport.localPatchRelativeVolumeDrift) < 1.0e-12;

    std::printf(
        "[smoke] OK=%s | planetMassDrift=%+.2e | thermalDrift=%+.2e | localVolumeDrift=%+.2e | averageSimulationMilliseconds=%.3f | averageMeshMilliseconds=%.3f | surfaceQuads=%u | globeQuads=%u\n",
        (renderSucceeded && conservationHealthy) ? "true" : "false",
        finalReport.planetDiagnostics.relativeMassDrift,
        finalReport.planetDiagnostics.relativeThermalEnergyDrift,
        finalReport.localPatchRelativeVolumeDrift,
        averageSimulationMilliseconds,
        averageMeshMilliseconds,
        worldState.surfaceVoxelMesh.emittedQuadCount,
        worldState.orbitalGlobeMesh.emittedQuadCount
    );

    diagnosticHud.shutdown();
    worldRenderer.shutdown();
    graphicsDevice.shutdown();
    SDL_DestroyWindow(hiddenWindow);
    SDL_Quit();
    return (renderSucceeded && conservationHealthy) ? 0 : 1;
}

} // namespace derivean::application::runtime
