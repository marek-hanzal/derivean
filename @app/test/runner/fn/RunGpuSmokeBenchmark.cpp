#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include "runner/fn/RunGpuContractSuites.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/type/FrameDiagnosticReport.hpp"
#include "world/service/WorldRenderer.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::application::test {

bool runGpuSmokeBenchmark(render::device::GraphicsDevice& graphicsDevice, SDL_Window* window) {
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.surfacePitchRadians = -0.35f;

    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    render::world::WorldRenderer worldRenderer;
    if (!worldRenderer.initialize(graphicsDevice)) {
        gpuSimulationEngine.shutdown();
        return false;
    }

    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, 640U, 360U, 1.0f)) {
        worldRenderer.shutdown();
        gpuSimulationEngine.shutdown();
        return false;
    }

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
    auto* offscreenDepth = graphicsDevice.prepareDepthTarget(640U, 360U);

    const bool renderSucceeded = offscreenColor != nullptr && offscreenDepth != nullptr;
    const double initialLatitude = worldState.surfaceAnchor.latitudeDegrees;

    constexpr int benchmarkFrameCount = 30;
    const engine::camera::CameraRay initialCrosshairRay = engine::camera::computeCameraRayFromNormalizedScreen(
        worldState.cameraState,
        engine::camera::ViewMode::SurfaceVoxels,
        640.0f / 360.0f,
        0.5f,
        0.5f
    );
    const auto computeOnlyStart = std::chrono::steady_clock::now();
    for (int frameIndex = 0; frameIndex < benchmarkFrameCount; ++frameIndex) {
        if (frameIndex == 15) {
            for (int walkStep = 0; walkStep < 20; ++walkStep) {
                engine::world::moveSurfaceCameraAndReanchor(worldState, 0.25f, 0.35f, 0.0f);
            }
        }
        const double stepDeltaSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 0.016);
        const bool capturePlanetDiagnostics = (frameIndex == benchmarkFrameCount - 1);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuSimulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            stepDeltaSeconds,
            initialCrosshairRay.origin,
            initialCrosshairRay.directionUnit,
            capturePlanetDiagnostics
        );
        if (capturePlanetDiagnostics) {
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            gpuSimulationEngine.trackSubmittedFence(fence, true);
        } else {
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }
    }
    gpuSimulationEngine.pollCompletedReadbacks(worldState, true);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const auto computeOnlyEnd = std::chrono::steady_clock::now();
    const double averageGpuComputeMilliseconds =
        std::chrono::duration<double, std::milli>(computeOnlyEnd - computeOnlyStart).count() /
        static_cast<double>(benchmarkFrameCount);

    const glm::mat4 surfaceProjectionMatrix = engine::camera::computeReversedZProjectionMatrix(
        worldState.cameraState.verticalFieldOfViewRadians,
        640.0f / 360.0f,
        0.08f,
        400000.0f
    );
    const glm::mat4 surfaceViewMatrix =
        engine::camera::computeCameraViewMatrix(worldState.cameraState, engine::camera::ViewMode::SurfaceVoxels);
    const glm::vec3 surfaceCameraPosition =
        engine::camera::computeActiveCameraPosition(worldState.cameraState, engine::camera::ViewMode::SurfaceVoxels);
    const auto renderOnlyStart = std::chrono::steady_clock::now();
    for (int frameIndex = 0; frameIndex < benchmarkFrameCount && renderSucceeded; ++frameIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        worldRenderer.drawWorld(
            commandBuffer,
            offscreenColor,
            offscreenDepth,
            {colorTargetInfo.width, colorTargetInfo.height},
            gpuSimulationEngine,
            worldState,
            surfaceProjectionMatrix * surfaceViewMatrix,
            surfaceCameraPosition,
            glm::normalize(glm::vec3{0.4f, 0.85f, 0.35f})
        );
        worldRenderer.resolveHorizonSubmission(commandBuffer, SDL_SubmitGPUCommandBuffer(commandBuffer));
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const auto renderOnlyEnd = std::chrono::steady_clock::now();
    const double averageGpuRenderMilliseconds =
        std::chrono::duration<double, std::milli>(renderOnlyEnd - renderOnlyStart).count() /
        static_cast<double>(benchmarkFrameCount);

    if (renderSucceeded) {
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
        const engine::world::FrameDiagnosticReport globeReport = engine::world::buildFrameDiagnosticReport(
            worldState,
            gpuSimulationEngine.latestProbeResult(),
            640.0f / 360.0f,
            0.5f,
            0.5f,
            60.0
        );
        diagnosticHud.updateTelemetry(globeReport);

        SDL_GPUCommandBuffer* globeCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
            worldState.cameraState.verticalFieldOfViewRadians,
            640.0f / 360.0f,
            0.08f,
            400000.0f
        );
        const glm::mat4 viewMatrix =
            engine::camera::computeCameraViewMatrix(worldState.cameraState, engine::camera::ViewMode::OrbitalGlobe);
        const glm::vec3 globeCameraPosition =
            engine::camera::computeActiveCameraPosition(worldState.cameraState, engine::camera::ViewMode::OrbitalGlobe);
        worldRenderer.drawWorld(
            globeCommandBuffer,
            offscreenColor,
            offscreenDepth,
            {colorTargetInfo.width, colorTargetInfo.height},
            gpuSimulationEngine,
            worldState,
            projectionMatrix * viewMatrix,
            globeCameraPosition,
            glm::normalize(glm::vec3{0.4f, 0.85f, 0.35f})
        );
        diagnosticHud.renderOverlay(globeCommandBuffer, offscreenColor);
        const bool globeSubmitted = SDL_SubmitGPUCommandBuffer(globeCommandBuffer);
        diagnosticHud.finishFrameSubmission(globeSubmitted);
        worldRenderer.resolveHorizonSubmission(globeCommandBuffer, globeSubmitted);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    if (offscreenColor != nullptr) {
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), offscreenColor);
    }
    // Shut down the smoke-test RmlUi context before running independent suites that own their own DiagnosticHud (#97).
    diagnosticHud.shutdown();

    const bool walkMovedOnSphere = std::abs(worldState.surfaceAnchor.latitudeDegrees - initialLatitude) > 1.0e-6;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    const engine::world::FrameDiagnosticReport finalReport = engine::world::buildFrameDiagnosticReport(
        worldState,
        gpuSimulationEngine.latestProbeResult(),
        640.0f / 360.0f,
        0.5f,
        0.5f,
        60.0
    );

    const auto contracts = runFullGpuContracts({graphicsDevice, window, &gpuSimulationEngine});

    // Measure deep-time radiative jump GPU latency across all 1,089,538 cells (planet + 4 surface domains).
    const auto jumpBenchStart = std::chrono::steady_clock::now();
    constexpr int jumpBenchmarkCount = 30;
    for (int jumpIndex = 0; jumpIndex < jumpBenchmarkCount; ++jumpIndex) {
        SDL_GPUCommandBuffer* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuSimulationEngine.dispatchRadiativeTimeJump(jumpCommandBuffer, worldState, 86400.0);
        SDL_SubmitGPUCommandBuffer(jumpCommandBuffer);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const auto jumpBenchEnd = std::chrono::steady_clock::now();
    const double averageGpuJumpMilliseconds =
        std::chrono::duration<double, std::milli>(jumpBenchEnd - jumpBenchStart).count() /
        static_cast<double>(jumpBenchmarkCount);

    const bool gpuTestsPassed = renderSucceeded && walkMovedOnSphere && contracts.passed &&
        finalReport.inspectedVoxelColumn.hasValidHit &&
        finalReport.inspectedVoxelColumn.temperatureKelvin >= 1700.0 &&
        finalReport.inspectedVoxelColumn.temperatureKelvin <= 2700.0 &&
        std::abs(finalReport.planetDiagnostics.relativeMassDrift) < 1.0e-5 &&
        std::abs(finalReport.planetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-5;

    std::printf("[gpu-tests] OK=%s", gpuTestsPassed ? "true" : "false");
    printGpuContractSummary(contracts);
    std::printf(
        " | gpuPlanetMassDrift=%+.2e | gpuBudgetDrift=%+.2e | gpuComputeMs=%.3f | gpuRenderMs=%.3f | gpuTotalMs=%.3f | gpuJumpMs=%.3f | planetCells=%u | surfaceCells=%u | pCores=%u | eCores=%u | probeHit=%s (%.2f K)\n",
        finalReport.planetDiagnostics.relativeMassDrift,
        finalReport.planetDiagnostics.relativeEnergyBudgetDrift,
        averageGpuComputeMilliseconds,
        averageGpuRenderMilliseconds,
        averageGpuComputeMilliseconds + averageGpuRenderMilliseconds,
        averageGpuJumpMilliseconds,
        finalReport.gpuPlanetCellCount,
        finalReport.gpuSurfaceCellCount,
        finalReport.performanceCoreWorkerCount,
        finalReport.efficiencyCoreWorkerCount,
        finalReport.inspectedVoxelColumn.hasValidHit ? "true" : "false",
        finalReport.inspectedVoxelColumn.temperatureKelvin
    );

    worldRenderer.shutdown();
    gpuSimulationEngine.shutdown();
    return gpuTestsPassed;
}

} // namespace derivean::application::test
