#include "device/service/GraphicsDevice.hpp"
#include "frame/fn/RecordSimulationAndCaptureTelemetry.hpp"
#include "frame/presentation/fn/PrepareWorldPresentation.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "input/pointer/fn/ApplyViewModePointerCapture.hpp"
#include "input/surface/fn/ApplySurfaceKeyboardMovement.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/service/OrbitalPointerPicking.hpp"
#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "ui/fn/MeasureFramePreparationAndSubmissionMilliseconds.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <algorithm>
#include <chrono>
#include <cstdio>

namespace {

constexpr std::uint64_t kPlanetDiagnosticsReadbackIntervalFrames = 30ULL;

int runDesktopWindow(SDL_Window* mainWindow) {
    using namespace derivean;

    application::input::DesktopEventQueue desktopEvents;
    if (!desktopEvents.initialize(mainWindow)) {
        std::fprintf(stderr, "[application] Could not initialize the desktop event queue: %s\n", SDL_GetError());
        return 1;
    }
    const auto initialViewport = application::input::readDesktopViewport(mainWindow);
    if (!initialViewport) {
        std::fprintf(stderr, "[application] Could not read window viewport: %s\n", SDL_GetError());
        return 1;
    }
    auto viewport = *initialViewport;

    // The device outlives every simulation, renderer, HUD and picking resource below.
    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(mainWindow)) {
        return 1;
    }

    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);

    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        return 1;
    }

    render::world::WorldRenderer worldRenderer;
    if (!worldRenderer.initialize(graphicsDevice)) {
        return 1;
    }

    application::ui::DiagnosticHud diagnosticOverlay;
    if (!diagnosticOverlay.initialize(
            graphicsDevice,
            viewport.pixelWidth,
            viewport.pixelHeight,
            application::input::computeWindowPixelDensity(viewport)
        )) {
        return 1;
    }

    application::input::OrbitalPointerPicking orbitalPicking;
    if (!orbitalPicking.initialize(graphicsDevice)) {
        return 1;
    }

    application::input::DesktopInputState inputState{};
    std::uint64_t previousCounterTicks = SDL_GetTicksNS();
    std::uint64_t previousFrameTicks = previousCounterTicks;
    std::uint64_t frameCounter = 0ULL;
    double smoothedFramesPerSecond = 60.0;
    double previousFramePreparationAndSubmissionMilliseconds = 0.0;

    while (inputState.applicationRunning) {
        const std::uint64_t currentCounterTicks = SDL_GetTicksNS();
        const double currentWallClockSeconds = static_cast<double>(currentCounterTicks) * 1.0e-9;
        const double wallDeltaSeconds = static_cast<double>(currentCounterTicks - previousCounterTicks) * 1.0e-9;
        previousCounterTicks = currentCounterTicks;
        // Charge the interval to the mode that was active before this frame's input changes it.
        if (!gpuSimulationEngine.hasOrbitalTimeJumpBatchInFlight()) {
            engine::world::accumulateLiveSimulationTime(worldState, wallDeltaSeconds);
        }

        // Harvest completed GPU probe & planet readbacks BEFORE processing input events so
        // Shift+Click teleport and locomotion always consume the latest rendered view's probe (#110).
        gpuSimulationEngine.pollCompletedReadbacks(worldState, false);
        engine::player::completePendingCrosshairTeleport(worldState);

        SDL_Event event{};
        while (desktopEvents.poll(event)) {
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

        if (!inputState.applicationRunning) {
            break;
        }
        if (gpuSimulationEngine.hasOrbitalTimeJumpBatchInFlight()) {
            // Keep pumping input while the presented batch completes (SDL timing contract in docs/credits.md).
            SDL_Delay(1);
            continue;
        }
        const double frameDeltaSeconds = std::clamp(
            static_cast<double>(currentCounterTicks - previousFrameTicks) * 1.0e-9, 0.0005, 0.1
        );
        previousFrameTicks = currentCounterTicks;
        smoothedFramesPerSecond = smoothedFramesPerSecond * 0.92 + (1.0 / frameDeltaSeconds) * 0.08;

        const auto orbitalHover = orbitalPicking.update(mainWindow, worldState, inputState, viewport);
        application::input::applySurfaceKeyboardMovement(mainWindow, worldState, inputState, frameDeltaSeconds);

        const auto framePreparationStartTime = std::chrono::steady_clock::now();
        const engine::camera::ViewMode viewModeBeforeTransition = worldState.activeViewMode;
        if (const auto requestedOverlayMode = diagnosticOverlay.consumePendingOrbitalDiagnosticOverlayMode()) {
            worldState.cameraState.orbitalDiagnosticOverlayMode = *requestedOverlayMode;
        }
        gpuSimulationEngine.preparePendingSurfaceTransition(worldState);

        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[application] Could not acquire a frame command buffer: %s\n", SDL_GetError());
            return 1;
        }
        SDL_GPUTexture* swapchainTexture = nullptr;
        std::uint32_t swapchainWidth = 0;
        std::uint32_t swapchainHeight = 0;
        const bool requestPlanetSnapshot = (frameCounter % kPlanetDiagnosticsReadbackIntervalFrames == 0ULL);

        if (SDL_WaitAndAcquireGPUSwapchainTexture(commandBuffer, mainWindow, &swapchainTexture, &swapchainWidth, &swapchainHeight) &&
            swapchainTexture != nullptr) {
            auto* depthTarget = graphicsDevice.prepareDepthTarget(swapchainWidth, swapchainHeight);

            const float swapchainAspect = application::input::computeDrawableAspectRatio(swapchainWidth, swapchainHeight);
            diagnosticOverlay.updateTelemetry(application::frame::recordSimulationAndCaptureTelemetry(
                commandBuffer,
                gpuSimulationEngine,
                worldState,
                swapchainAspect,
                application::input::computeNormalizedDesktopPointerPosition(inputState, viewport),
                smoothedFramesPerSecond,
                previousFramePreparationAndSubmissionMilliseconds,
                requestPlanetSnapshot,
                orbitalHover
            ), currentWallClockSeconds);

            const auto presentation = application::frame::prepareWorldPresentation(
                worldState, gpuSimulationEngine.latestProbeResult(), swapchainAspect
            );
            const bool colorTargetReady = worldRenderer.drawWorld(
                commandBuffer,
                swapchainTexture,
                depthTarget,
                {swapchainWidth, swapchainHeight},
                gpuSimulationEngine,
                worldState,
                presentation.viewProjection,
                presentation.cameraPosition,
                presentation.shadingDirection,
                SDL_GetWindowDisplayScale(mainWindow)
            );
            if (colorTargetReady) {
                diagnosticOverlay.renderOverlay(commandBuffer, swapchainTexture);
            }

            SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            orbitalPicking.rememberPresentedDepth(
                frameFence != nullptr && worldRenderer.orbitalGlobeDepthRecorded() ? depthTarget : nullptr,
                {swapchainWidth, swapchainHeight}, presentation.viewProjection, inputState.orbitalPointerGeneration
            );
            diagnosticOverlay.finishFrameSubmission(frameFence != nullptr);
            worldRenderer.resolveHorizonSubmission(commandBuffer, frameFence != nullptr);
            gpuSimulationEngine.trackSubmittedFence(frameFence, requestPlanetSnapshot, &worldState, true);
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

    return 0;
}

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
    const int exitCode = runDesktopWindow(mainWindow);
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return exitCode;
}
