// Cohesive native SDL3 desktop application runtime, deep-time controls, and GPU frame loop (421 lines).
#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace {

constexpr float kMouseLookSensitivityRadiansPerPixel = 0.0024f;
constexpr float kMaximumPitchRadians = 1.54f;
constexpr double kDoubleSpaceWindowSeconds = 0.280;
constexpr float kOrbitalGlobeRenderRadius = 10.0f;
constexpr std::uint64_t kPlanetDiagnosticsReadbackIntervalFrames = 30ULL;
constexpr double kSecondsPerDay = 86400.0;
constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;

float computeDisplayPixelScale(SDL_Window* window) noexcept {
    int pixelWidth = 1440;
    int pixelHeight = 900;
    int logicalWidth = 1440;
    int logicalHeight = 900;
    SDL_GetWindowSizeInPixels(window, &pixelWidth, &pixelHeight);
    SDL_GetWindowSize(window, &logicalWidth, &logicalHeight);
    if (logicalWidth > 0) {
        return static_cast<float>(pixelWidth) / static_cast<float>(logicalWidth);
    }
    return 1.0f;
}

} // namespace

int main(int /*argumentCount*/, char** /*argumentValues*/) {
    using namespace derivean;

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[application] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* mainWindow = SDL_CreateWindow(
        "DeRivean - Slice 1: Radiative Cooling & Deep-Time Continuum",
        1440,
        900,
        SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY
    );
    if (mainWindow == nullptr) {
        std::fprintf(stderr, "[application] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }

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

    int pixelWidth = 1440;
    int pixelHeight = 900;
    SDL_GetWindowSizeInPixels(mainWindow, &pixelWidth, &pixelHeight);

    application::ui::DiagnosticHud diagnosticOverlay;
    if (!diagnosticOverlay.initialize(
            graphicsDevice,
            static_cast<std::uint32_t>(pixelWidth),
            static_cast<std::uint32_t>(pixelHeight),
            computeDisplayPixelScale(mainWindow)
        )) {
        worldRenderer.shutdown();
        gpuSimulationEngine.shutdown();
        graphicsDevice.shutdown();
        SDL_DestroyWindow(mainWindow);
        SDL_Quit();
        return 1;
    }

    bool applicationRunning = true;
    bool globeLeftMouseDragging = false;
    float globeDragAccumulatedPixels = 0.0f;
    float pointerNormalizedX = 0.5f;
    float pointerNormalizedY = 0.5f;
    double lastSpacePressTimestampSeconds = -1.0e9;
    std::uint64_t previousCounterTicks = SDL_GetTicksNS();
    std::uint64_t frameCounter = 0ULL;
    double smoothedFramesPerSecond = 60.0;

    auto applyViewModePointerCapture = [&](engine::camera::ViewMode viewMode) {
        const bool shouldLockPointer = (viewMode == engine::camera::ViewMode::SurfaceVoxels);
        SDL_SetWindowRelativeMouseMode(mainWindow, shouldLockPointer);
    };

    while (applicationRunning) {
        const std::uint64_t currentCounterTicks = SDL_GetTicksNS();
        const double currentWallClockSeconds = static_cast<double>(currentCounterTicks) * 1.0e-9;
        const double frameDeltaSeconds =
            std::clamp(static_cast<double>(currentCounterTicks - previousCounterTicks) * 1.0e-9, 0.0005, 0.1);
        previousCounterTicks = currentCounterTicks;
        smoothedFramesPerSecond = smoothedFramesPerSecond * 0.92 + (1.0 / frameDeltaSeconds) * 0.08;

        int logicalWidth = 1440;
        int logicalHeight = 900;
        SDL_GetWindowSize(mainWindow, &logicalWidth, &logicalHeight);
        const float aspectRatio =
            static_cast<float>(std::max(logicalWidth, 1)) / static_cast<float>(std::max(logicalHeight, 1));

        SDL_Event event{};
        while (SDL_PollEvent(&event)) {
            if (event.type == SDL_EVENT_QUIT) {
                applicationRunning = false;
            } else if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED || event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED) {
                SDL_GetWindowSizeInPixels(mainWindow, &pixelWidth, &pixelHeight);
                graphicsDevice.ensureDepthTargetSize(
                    static_cast<std::uint32_t>(pixelWidth),
                    static_cast<std::uint32_t>(pixelHeight)
                );
                diagnosticOverlay.resizeViewport(
                    static_cast<std::uint32_t>(pixelWidth),
                    static_cast<std::uint32_t>(pixelHeight),
                    computeDisplayPixelScale(mainWindow)
                );
            } else if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
                const SDL_Keycode keyCode = event.key.key;
                if (keyCode == SDLK_ESCAPE) {
                    if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
                        applyViewModePointerCapture(worldState.activeViewMode);
                    } else if (SDL_GetWindowRelativeMouseMode(mainWindow)) {
                        SDL_SetWindowRelativeMouseMode(mainWindow, false);
                    } else {
                        applicationRunning = false;
                    }
                } else if (keyCode == SDLK_M || keyCode == SDLK_I || keyCode == SDLK_TAB) {
                    globeLeftMouseDragging = false;
                    const engine::camera::ViewMode nextMode =
                        (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels)
                            ? engine::camera::ViewMode::OrbitalGlobe
                            : engine::camera::ViewMode::SurfaceVoxels;
                    engine::world::switchActiveViewMode(worldState, nextMode);
                    applyViewModePointerCapture(worldState.activeViewMode);
                } else if (keyCode == SDLK_SPACE) {
                    if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                        worldState.isSimulationPaused = !worldState.isSimulationPaused;
                    } else {
                        if (currentWallClockSeconds - lastSpacePressTimestampSeconds <= kDoubleSpaceWindowSeconds) {
                            worldState.cameraState.isWalkModeEnabled = !worldState.cameraState.isWalkModeEnabled;
                            lastSpacePressTimestampSeconds = -1.0e9;
                        } else {
                            lastSpacePressTimestampSeconds = currentWallClockSeconds;
                        }
                    }
                } else if (keyCode == SDLK_0 || keyCode == SDLK_P) {
                    worldState.isSimulationPaused = !worldState.isSimulationPaused;
                } else if (keyCode == SDLK_1) {
                    worldState.pendingRadiativeTimeJumpSeconds += kSecondsPerDay;
                } else if (keyCode == SDLK_2) {
                    worldState.pendingRadiativeTimeJumpSeconds += 10.0 * kSecondsPerDay;
                } else if (keyCode == SDLK_3) {
                    worldState.pendingRadiativeTimeJumpSeconds += 100.0 * kSecondsPerDay;
                } else if (keyCode == SDLK_4) {
                    worldState.pendingRadiativeTimeJumpSeconds += kSecondsPerJulianYear;
                } else if (keyCode == SDLK_5) {
                    worldState.pendingRadiativeTimeJumpSeconds += 10.0 * kSecondsPerJulianYear;
                } else if (keyCode == SDLK_PERIOD) {
                    worldState.isSimulationPaused = true;
                    worldState.pendingSingleStepCount += 1U;
                } else if (keyCode == SDLK_R) {
                    engine::world::resetSimulationWorld(worldState);
                } else if (keyCode == SDLK_F) {
                    worldState.cameraState.isWalkModeEnabled = !worldState.cameraState.isWalkModeEnabled;
                }
            } else if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
                const bool pointerLocked = SDL_GetWindowRelativeMouseMode(mainWindow);
                const int rmlButtonIndex = (event.button.button == SDL_BUTTON_LEFT) ? 0 : 1;
                const bool hudConsumedClick =
                    !pointerLocked &&
                    diagnosticOverlay.processMouseButtonDown(event.button.x, event.button.y, rmlButtonIndex);
                if (!hudConsumedClick) {
                    if (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
                        if (!pointerLocked) {
                            SDL_SetWindowRelativeMouseMode(mainWindow, true);
                        }
                    } else if (event.button.button == SDL_BUTTON_LEFT) {
                        globeLeftMouseDragging = true;
                        globeDragAccumulatedPixels = 0.0f;
                    }
                }
            } else if (event.type == SDL_EVENT_MOUSE_BUTTON_UP) {
                const bool pointerLocked = SDL_GetWindowRelativeMouseMode(mainWindow);
                const int rmlButtonIndex = (event.button.button == SDL_BUTTON_LEFT) ? 0 : 1;
                const bool hudConsumedRelease =
                    !pointerLocked &&
                    diagnosticOverlay.processMouseButtonUp(event.button.x, event.button.y, rmlButtonIndex);
                if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe &&
                    event.button.button == SDL_BUTTON_LEFT) {
                    const bool wasCleanClick = !hudConsumedRelease && globeLeftMouseDragging && (globeDragAccumulatedPixels <= 4.0f);
                    globeLeftMouseDragging = false;
                    if (wasCleanClick) {
                        const float normalizedX = event.button.x / static_cast<float>(std::max(logicalWidth, 1));
                        const float normalizedY = event.button.y / static_cast<float>(std::max(logicalHeight, 1));
                        const engine::camera::CameraRay ray = engine::camera::computeCameraRayFromNormalizedScreen(
                            worldState.cameraState,
                            engine::camera::ViewMode::OrbitalGlobe,
                            aspectRatio,
                            normalizedX,
                            normalizedY
                        );
                        const engine::globe::GlobeRaycastHit globeHit = engine::globe::raycastOrbitalGlobe(
                            ray.origin,
                            ray.directionUnit,
                            kOrbitalGlobeRenderRadius
                        );
                        if (globeHit.hasValidHit) {
                            engine::world::landAtPlanetDirection(worldState, globeHit.unitDirection);
                            applyViewModePointerCapture(worldState.activeViewMode);
                        }
                    }
                }
            } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
                pointerNormalizedX = event.motion.x / static_cast<float>(std::max(logicalWidth, 1));
                pointerNormalizedY = event.motion.y / static_cast<float>(std::max(logicalHeight, 1));
                if (!SDL_GetWindowRelativeMouseMode(mainWindow)) {
                    diagnosticOverlay.processMouseMotion(event.motion.x, event.motion.y);
                }

                if (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
                    if (SDL_GetWindowRelativeMouseMode(mainWindow)) {
                        worldState.cameraState.surfaceYawRadians += event.motion.xrel * kMouseLookSensitivityRadiansPerPixel;
                        worldState.cameraState.surfacePitchRadians = std::clamp(
                            worldState.cameraState.surfacePitchRadians - event.motion.yrel * kMouseLookSensitivityRadiansPerPixel,
                            -kMaximumPitchRadians,
                            kMaximumPitchRadians
                        );
                    }
                } else if (globeLeftMouseDragging) {
                    globeDragAccumulatedPixels += std::hypot(event.motion.xrel, event.motion.yrel);
                    const float altitudeRatio = std::max(
                        0.08f,
                        (worldState.cameraState.orbitalDistanceUnits - kOrbitalGlobeRenderRadius) /
                            kOrbitalGlobeRenderRadius
                    );
                    const float dragRadiansPerPixel =
                        (2.0f * altitudeRatio * std::tan(0.5f * worldState.cameraState.verticalFieldOfViewRadians)) /
                        static_cast<float>(std::max(logicalHeight, 1));
                    const float orbitScale = dragRadiansPerPixel * 0.85f;
                    worldState.cameraState.orbitalAzimuthRadians += event.motion.xrel * orbitScale;
                    worldState.cameraState.orbitalElevationRadians = std::clamp(
                        worldState.cameraState.orbitalElevationRadians + event.motion.yrel * orbitScale,
                        -1.48f,
                        1.48f
                    );
                }
            } else if (event.type == SDL_EVENT_MOUSE_WHEEL) {
                if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                    worldState.cameraState.orbitalDistanceUnits = std::clamp(
                        worldState.cameraState.orbitalDistanceUnits * std::pow(0.90f, event.wheel.y),
                        11.8f,
                        65.0f
                    );
                } else if (!worldState.cameraState.isWalkModeEnabled) {
                    const float speedMultiplier = (event.wheel.y > 0.0f) ? 1.25f : 0.8f;
                    worldState.cameraState.surfaceMoveSpeedMetersPerSecond = std::clamp(
                        worldState.cameraState.surfaceMoveSpeedMetersPerSecond * speedMultiplier,
                        1.5f,
                        800.0f
                    );
                }
            }
        }

        // Non-blocking poll of previous frame's GPU crosshair probe and periodic E-core planet conservation reduction.
        gpuSimulationEngine.pollCompletedReadbacks(worldState, false);

        if (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
            SDL_GetWindowRelativeMouseMode(mainWindow)) {
            const bool* keyboardState = SDL_GetKeyboardState(nullptr);
            const bool isSprinting = keyboardState[SDL_SCANCODE_LSHIFT] || keyboardState[SDL_SCANCODE_RSHIFT];
            const float sprintMultiplier = isSprinting ? 5.0f : 1.0f;
            const float travelMeters =
                worldState.cameraState.surfaceMoveSpeedMetersPerSecond * sprintMultiplier * static_cast<float>(frameDeltaSeconds);

            const glm::vec3 forwardDirection = engine::camera::computeSurfaceForwardDirection(worldState.cameraState);
            const glm::vec3 horizontalForward = glm::normalize(glm::vec3{forwardDirection.x, 0.0f, forwardDirection.z});
            const glm::vec3 rightDirection = glm::normalize(glm::cross(horizontalForward, glm::vec3{0.0f, 1.0f, 0.0f}));
            const glm::vec3 moveForward = worldState.cameraState.isWalkModeEnabled ? horizontalForward : forwardDirection;

            glm::vec3 displacement{0.0f, 0.0f, 0.0f};
            if (keyboardState[SDL_SCANCODE_W]) displacement += moveForward * travelMeters;
            if (keyboardState[SDL_SCANCODE_S]) displacement -= moveForward * travelMeters;
            if (keyboardState[SDL_SCANCODE_D]) displacement += rightDirection * travelMeters;
            if (keyboardState[SDL_SCANCODE_A]) displacement -= rightDirection * travelMeters;
            if (!worldState.cameraState.isWalkModeEnabled) {
                if (keyboardState[SDL_SCANCODE_SPACE] || keyboardState[SDL_SCANCODE_E]) displacement.y += travelMeters;
                if (keyboardState[SDL_SCANCODE_LCTRL] || keyboardState[SDL_SCANCODE_C] || keyboardState[SDL_SCANCODE_Q]) {
                    displacement.y -= travelMeters;
                }
            }

            if (glm::dot(displacement, displacement) > 0.0f) {
                engine::world::moveSurfaceCameraAndReanchor(worldState, displacement.x, -displacement.z, displacement.y);
            }
        }

        worldState.pendingRadiativeTimeJumpSeconds += diagnosticOverlay.consumePendingTimeJumpSeconds();
        gpuSimulationEngine.preparePendingSurfaceTransition(worldState);
        const double simulationStepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, frameDeltaSeconds);
        const engine::world::FrameDiagnosticReport report = engine::world::buildFrameDiagnosticReport(
            worldState,
            gpuSimulationEngine.latestProbeResult(),
            aspectRatio,
            pointerNormalizedX,
            pointerNormalizedY,
            smoothedFramesPerSecond
        );
        diagnosticOverlay.updateTelemetry(report);

        const auto dispatchStartTime = std::chrono::steady_clock::now();
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        SDL_GPUTexture* swapchainTexture = nullptr;
        std::uint32_t swapchainWidth = 0;
        std::uint32_t swapchainHeight = 0;
        const bool requestPlanetSnapshot = (frameCounter % kPlanetDiagnosticsReadbackIntervalFrames == 0ULL);

        if (SDL_WaitAndAcquireGPUSwapchainTexture(commandBuffer, mainWindow, &swapchainTexture, &swapchainWidth, &swapchainHeight) &&
            swapchainTexture != nullptr) {
            graphicsDevice.ensureDepthTargetSize(swapchainWidth, swapchainHeight);

            const engine::camera::CameraRay crosshairRay = engine::camera::computeCameraRayFromNormalizedScreen(
                worldState.cameraState,
                engine::camera::ViewMode::SurfaceVoxels,
                static_cast<float>(swapchainWidth) / static_cast<float>(std::max(swapchainHeight, 1U)),
                0.5f,
                0.5f
            );

            gpuSimulationEngine.dispatchFrameSimulation(
                commandBuffer,
                worldState,
                simulationStepSeconds,
                crosshairRay.origin,
                crosshairRay.directionUnit,
                requestPlanetSnapshot
            );

            const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
                worldState.cameraState.verticalFieldOfViewRadians,
                static_cast<float>(swapchainWidth) / static_cast<float>(std::max(swapchainHeight, 1U)),
                0.08f,
                400000.0f
            );
            const glm::mat4 viewMatrix =
                engine::camera::computeCameraViewMatrix(worldState.cameraState, worldState.activeViewMode);

            const glm::vec3 cameraPosition =
                engine::camera::computeActiveCameraPosition(worldState.cameraState, worldState.activeViewMode);
            const glm::vec3 shadingDirection = (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe)
                ? glm::normalize(cameraPosition)
                : glm::normalize(glm::vec3{0.42f, 0.85f, 0.32f});

            worldRenderer.drawWorld(
                commandBuffer,
                swapchainTexture,
                graphicsDevice.depthTexture(),
                gpuSimulationEngine,
                worldState,
                projectionMatrix * viewMatrix,
                cameraPosition,
                shadingDirection
            );
            diagnosticOverlay.renderOverlay(commandBuffer, swapchainTexture);

            SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            gpuSimulationEngine.trackSubmittedFence(frameFence, requestPlanetSnapshot);
        } else {
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }

        const auto dispatchEndTime = std::chrono::steady_clock::now();
        worldState.lastGpuDispatchMilliseconds =
            std::chrono::duration<double, std::milli>(dispatchEndTime - dispatchStartTime).count();
        ++frameCounter;
    }

    diagnosticOverlay.shutdown();
    worldRenderer.shutdown();
    gpuSimulationEngine.shutdown();
    graphicsDevice.shutdown();
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return 0;
}
