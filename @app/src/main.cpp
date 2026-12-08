// Cohesive desktop application loop owning fixed 1/60 s split-clock micro-stepping, orbit-only time-warp dispatch, adaptive ground-to-space projection, and SDL_GPU presentation (322 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "input/fn/DesktopInputHandler.hpp"
#include "input/service/OrbitalPointerPicking.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "ui/fn/MeasureFramePreparationAndSubmissionMilliseconds.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <glm/geometric.hpp>

namespace {

constexpr std::uint64_t kPlanetDiagnosticsReadbackIntervalFrames = 30ULL;

} // namespace

int main(int /*argumentCount*/, char** /*argumentValues*/) {
    using namespace derivean;

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[application] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* mainWindow = SDL_CreateWindow(
        "DeRivean",
        1440,
        900,
        SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY
    );
    if (mainWindow == nullptr) {
        std::fprintf(stderr, "[application] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }
    const auto initialViewport = application::input::readDesktopViewport(mainWindow);
    if (!initialViewport) {
        std::fprintf(stderr, "[application] Could not read window viewport: %s\n", SDL_GetError());
        SDL_DestroyWindow(mainWindow);
        SDL_Quit();
        return 1;
    }
    auto viewport = *initialViewport;

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(mainWindow)) {
        SDL_DestroyWindow(mainWindow);
        SDL_Quit();
        return 1;
    }

    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);

    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        graphicsDevice.shutdown();
        SDL_DestroyWindow(mainWindow);
        SDL_Quit();
        return 1;
    }

    render::world::WorldRenderer worldRenderer;
    if (!worldRenderer.initialize(graphicsDevice)) {
        gpuSimulationEngine.shutdown();
        graphicsDevice.shutdown();
        SDL_DestroyWindow(mainWindow);
        SDL_Quit();
        return 1;
    }

    application::ui::DiagnosticHud diagnosticOverlay;
    if (!diagnosticOverlay.initialize(
            graphicsDevice,
            viewport.pixelWidth,
            viewport.pixelHeight,
            application::input::computeWindowPixelDensity(viewport)
        )) {
        worldRenderer.shutdown();
        gpuSimulationEngine.shutdown();
        graphicsDevice.shutdown();
        SDL_DestroyWindow(mainWindow);
        SDL_Quit();
        return 1;
    }

    application::input::OrbitalPointerPicking orbitalPicking;
    if (!orbitalPicking.initialize(graphicsDevice)) {
        orbitalPicking.shutdown();
        diagnosticOverlay.shutdown();
        worldRenderer.shutdown();
        gpuSimulationEngine.shutdown();
        graphicsDevice.shutdown();
        SDL_DestroyWindow(mainWindow);
        SDL_Quit();
        return 1;
    }

    application::input::DesktopInputState inputState{};
    std::uint64_t previousCounterTicks = SDL_GetTicksNS();
    std::uint64_t frameCounter = 0ULL;
    double smoothedFramesPerSecond = 60.0;
    double previousFramePreparationAndSubmissionMilliseconds = 0.0;

    while (inputState.applicationRunning) {
        const std::uint64_t currentCounterTicks = SDL_GetTicksNS();
        const double currentWallClockSeconds = static_cast<double>(currentCounterTicks) * 1.0e-9;
        const double wallDeltaSeconds = static_cast<double>(currentCounterTicks - previousCounterTicks) * 1.0e-9;
        previousCounterTicks = currentCounterTicks;
        // Charge the interval to the mode that was active before this frame's input changes it.
        engine::world::accumulateLiveSimulationTime(worldState, wallDeltaSeconds);
        const double frameDeltaSeconds = std::clamp(wallDeltaSeconds, 0.0005, 0.1);
        smoothedFramesPerSecond = smoothedFramesPerSecond * 0.92 + (1.0 / frameDeltaSeconds) * 0.08;

        // Harvest completed GPU probe & planet readbacks BEFORE processing input events so
        // Shift+Click teleport and locomotion always consume the latest rendered view's probe (#110).
        gpuSimulationEngine.pollCompletedReadbacks(worldState, false);
        engine::player::completePendingCrosshairTeleport(worldState);

        SDL_Event event{};
        while (SDL_PollEvent(&event)) {
            application::input::handleDesktopEvent(
                event,
                mainWindow,
                diagnosticOverlay,
                worldState,
                inputState,
                viewport,
                currentWallClockSeconds
            );
        }

        const auto orbitalHover = orbitalPicking.update(mainWindow, worldState, inputState, viewport);
        application::input::applySurfaceKeyboardMovement(mainWindow, worldState, inputState, frameDeltaSeconds);

        const auto framePreparationStartTime = std::chrono::steady_clock::now();
        const engine::camera::ViewMode viewModeBeforeTransition = worldState.activeViewMode;
        const double hudJumpSeconds = diagnosticOverlay.consumePendingTimeJumpSeconds();
        if (hudJumpSeconds > 0.0) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, hudJumpSeconds);
        }
        if (const auto requestedWarpRate = diagnosticOverlay.consumePendingWarpRateSecondsPerRealSecond()) {
            engine::world::setOrbitalWarpRate(worldState, *requestedWarpRate);
        }
        if (const auto requestedOverlayMode = diagnosticOverlay.consumePendingOrbitalDiagnosticOverlayMode()) {
            worldState.cameraState.orbitalDiagnosticOverlayMode = *requestedOverlayMode;
        }
        gpuSimulationEngine.preparePendingSurfaceTransition(worldState);

        const bool orbitalWarpPending = engine::world::hasActiveOrbitalTimeWarpWork(worldState);

        const engine::world::FrameDiagnosticReport report = engine::world::buildFrameDiagnosticReport(
            worldState,
            gpuSimulationEngine.latestProbeResult(),
            application::input::computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight),
            inputState.pointerNormalizedX,
            inputState.pointerNormalizedY,
            smoothedFramesPerSecond,
            previousFramePreparationAndSubmissionMilliseconds,
            orbitalHover
        );
        diagnosticOverlay.updateTelemetry(report);

        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        SDL_GPUTexture* swapchainTexture = nullptr;
        std::uint32_t swapchainWidth = 0;
        std::uint32_t swapchainHeight = 0;
        const bool requestPlanetSnapshot = (frameCounter % kPlanetDiagnosticsReadbackIntervalFrames == 0ULL);

        if (SDL_WaitAndAcquireGPUSwapchainTexture(commandBuffer, mainWindow, &swapchainTexture, &swapchainWidth, &swapchainHeight) &&
            swapchainTexture != nullptr) {
            auto* depthTarget = graphicsDevice.prepareDepthTarget(swapchainWidth, swapchainHeight);

            const float swapchainAspect = application::input::computeDrawableAspectRatio(swapchainWidth, swapchainHeight);
            const engine::camera::CameraRay crosshairRay =
                engine::player::resolveSurfaceProbeRayForFrame(worldState, swapchainAspect);

            const bool simulationReady = gpuSimulationEngine.beginFrameSubmission(commandBuffer, worldState);
            const std::uint32_t fixedMicroStepCount = simulationReady && !orbitalWarpPending
                ? engine::world::consumeDeterministicMicroStepCount(worldState)
                : 0U;

            if (simulationReady && orbitalWarpPending) {
                gpuSimulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, frameDeltaSeconds, 32U);
                gpuSimulationEngine.dispatchFrameSimulation(
                    commandBuffer,
                    worldState,
                    0.0,
                    crosshairRay.origin,
                    crosshairRay.directionUnit,
                    requestPlanetSnapshot
                );
            } else if (fixedMicroStepCount == 0U) {
                gpuSimulationEngine.dispatchFrameSimulation(
                    commandBuffer,
                    worldState,
                    0.0,
                    crosshairRay.origin,
                    crosshairRay.directionUnit,
                    requestPlanetSnapshot
                );
            } else {
                for (std::uint32_t microStep = 0U; microStep < fixedMicroStepCount; ++microStep) {
                    engine::world::advanceWorldSimulationClock(worldState, engine::world::kCanonicalMicroStepSeconds);
                    worldState.completedSimulationSteps += 1ULL;
                    const bool isLastMicroStep = (microStep + 1U == fixedMicroStepCount);
                    gpuSimulationEngine.dispatchFrameSimulation(
                        commandBuffer,
                        worldState,
                        engine::world::kCanonicalMicroStepSeconds,
                        crosshairRay.origin,
                        crosshairRay.directionUnit,
                        isLastMicroStep && requestPlanetSnapshot
                    );
                }
            }

            const auto& activeProbe = gpuSimulationEngine.latestProbeResult();
            const float localGroundElevationMeters =
                (activeProbe.patchValidFlag > 0.5f && std::isfinite(activeProbe.playerFootSurfaceHeightMeters))
                    ? activeProbe.playerFootSurfaceHeightMeters
                    : ((worldState.latestSurfaceProbeResult.patchValidFlag > 0.5f &&
                        std::isfinite(worldState.latestSurfaceProbeResult.playerFootSurfaceHeightMeters))
                           ? worldState.latestSurfaceProbeResult.playerFootSurfaceHeightMeters
                           : (worldState.cameraState.surfacePositionMeters.y -
                              worldState.cameraState.eyeHeightAboveSurfaceMeters));
            const float heightAboveGroundMeters =
                std::max(0.0f, worldState.cameraState.surfacePositionMeters.y - localGroundElevationMeters);
            // Scale Reversed-Z near clip plane strictly by height ABOVE local terrain (never elevation above
            // sea level), so standing on a +6 km Airy mountain keeps near = 0.08 m without slicing the ground.
            const float nearPlaneMeters =
                (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels)
                    ? std::max(0.08f, std::max(0.0f, heightAboveGroundMeters - 200.0f) * 0.0005f)
                    : 0.08f;
            const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
                worldState.cameraState.verticalFieldOfViewRadians,
                swapchainAspect,
                nearPlaneMeters,
                static_cast<float>(engine::gpu::gpuSurfaceRenderFarPlaneMeters)
            );
            const glm::mat4 viewMatrix =
                engine::camera::computeCameraViewMatrix(worldState.cameraState, worldState.activeViewMode);
            const glm::vec3 cameraPosition =
                engine::camera::computeActiveCameraPosition(worldState.cameraState, worldState.activeViewMode);
            const auto astronomyState = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
                worldState.planetConfiguration.astronomyConfiguration,
                engine::world::readWorldSimulationClock(worldState)
            );
            const auto& sunEcef = astronomyState.sunDirectionUnit;
            glm::vec3 shadingDirection{
                static_cast<float>(sunEcef.coordinateX),
                static_cast<float>(sunEcef.coordinateY),
                static_cast<float>(sunEcef.coordinateZ),
            };
            if (worldState.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
                const double localEast = derivean::simulation::math::computeDotProduct(sunEcef, worldState.surfaceAnchor.eastAxis);
                const double localUp = derivean::simulation::math::computeDotProduct(sunEcef, worldState.surfaceAnchor.upAxis);
                const double localNorth = derivean::simulation::math::computeDotProduct(sunEcef, worldState.surfaceAnchor.northAxis);
                shadingDirection = glm::normalize(glm::vec3{
                    static_cast<float>(localEast),
                    static_cast<float>(localUp),
                    static_cast<float>(-localNorth),
                });
            }

            const glm::mat4 viewProjection = projectionMatrix * viewMatrix;
            const bool colorTargetReady = worldRenderer.drawWorld(
                commandBuffer,
                swapchainTexture,
                depthTarget,
                {swapchainWidth, swapchainHeight},
                gpuSimulationEngine,
                worldState,
                viewProjection,
                cameraPosition,
                shadingDirection,
                SDL_GetWindowDisplayScale(mainWindow)
            );
            if (colorTargetReady) {
                diagnosticOverlay.renderOverlay(commandBuffer, swapchainTexture);
            }

            SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            orbitalPicking.rememberPresentedDepth(
                frameFence != nullptr && worldRenderer.orbitalGlobeDepthRecorded() ? depthTarget : nullptr,
                {swapchainWidth, swapchainHeight}, viewProjection, inputState.orbitalPointerGeneration
            );
            diagnosticOverlay.finishFrameSubmission(frameFence != nullptr);
            worldRenderer.resolveHorizonSubmission(commandBuffer, frameFence != nullptr);
            gpuSimulationEngine.trackSubmittedFence(frameFence, requestPlanetSnapshot, &worldState);
            if (worldState.activeViewMode != viewModeBeforeTransition) {
                application::input::applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
            }
        } else {
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }

        previousFramePreparationAndSubmissionMilliseconds =
            application::ui::measureFramePreparationAndSubmissionMilliseconds(framePreparationStartTime);
        ++frameCounter;
    }

    orbitalPicking.shutdown();
    diagnosticOverlay.shutdown();
    worldRenderer.shutdown();
    gpuSimulationEngine.shutdown();
    graphicsDevice.shutdown();
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return 0;
}
