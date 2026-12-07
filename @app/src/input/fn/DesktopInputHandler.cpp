// Cohesive SDL3 desktop input router for orbital/surface camera controls, macOS Shift+wheel handling, Tab-only view toggle, and orbital time-warp (316 lines).
#include "input/fn/DesktopInputHandler.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::application::input {

namespace {

constexpr float kMouseLookSensitivityRadiansPerPixel = 0.0024f;
constexpr float kMaximumPitchRadians = 1.54f;
constexpr double kDoubleSpaceWindowSeconds = 0.280;
constexpr float kOrbitalGlobeRenderRadius = 10.0f;
constexpr double kSecondsPerDay = 86400.0;
constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;

} // namespace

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

void applyViewModePointerCapture(SDL_Window* window, engine::camera::ViewMode viewMode) noexcept {
    const bool shouldLockPointer = (viewMode == engine::camera::ViewMode::SurfaceVoxels);
    SDL_SetWindowRelativeMouseMode(window, shouldLockPointer);
}

void handleDesktopEvent(
    const SDL_Event& event,
    SDL_Window* mainWindow,
    render::device::GraphicsDevice& graphicsDevice,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    int logicalWidth,
    int logicalHeight,
    double currentWallClockSeconds
) {
    const float aspectRatio =
        static_cast<float>(std::max(logicalWidth, 1)) / static_cast<float>(std::max(logicalHeight, 1));

    if (event.type == SDL_EVENT_QUIT) {
        inputState.applicationRunning = false;
        return;
    }

    if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED || event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED) {
        int pixelWidth = 1440;
        int pixelHeight = 900;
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
        return;
    }

    if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
        const SDL_Keycode keyCode = event.key.key;
        if (keyCode == SDLK_ESCAPE) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
                applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
            } else if (SDL_GetWindowRelativeMouseMode(mainWindow)) {
                SDL_SetWindowRelativeMouseMode(mainWindow, false);
            } else {
                inputState.applicationRunning = false;
            }
        } else if (keyCode == SDLK_TAB) {
            inputState.globeLeftMouseDragging = false;
            const engine::camera::ViewMode nextMode =
                (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels)
                    ? engine::camera::ViewMode::OrbitalGlobe
                    : engine::camera::ViewMode::SurfaceVoxels;
            engine::world::switchActiveViewMode(worldState, nextMode);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_SPACE) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                worldState.isSimulationPaused = !worldState.isSimulationPaused;
            } else if (currentWallClockSeconds - inputState.lastSpacePressTimestampSeconds <= kDoubleSpaceWindowSeconds) {
                worldState.cameraState.isWalkModeEnabled = !worldState.cameraState.isWalkModeEnabled;
                inputState.lastSpacePressTimestampSeconds = -1.0e9;
            } else {
                inputState.lastSpacePressTimestampSeconds = currentWallClockSeconds;
            }
        } else if (keyCode == SDLK_0 || keyCode == SDLK_P) {
            worldState.isSimulationPaused = !worldState.isSimulationPaused;
        } else if (keyCode == SDLK_1) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, kSecondsPerDay);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_2) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 10.0 * kSecondsPerDay);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_3) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 100.0 * kSecondsPerDay);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_4) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, kSecondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_5) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 10.0 * kSecondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_LEFTBRACKET || keyCode == SDLK_RIGHTBRACKET) {
            constexpr double kWarpLadder[5] = {
                0.0, kSecondsPerDay, kSecondsPerJulianYear / 12.0, kSecondsPerJulianYear, 10.0 * kSecondsPerJulianYear
            };
            int currentIdx = 0;
            for (int i = 0; i < 5; ++i) {
                if (worldState.orbitalWarpRateSecondsPerRealSecond >= kWarpLadder[i] - 1.0) {
                    currentIdx = i;
                }
            }
            const int nextIdx = std::clamp(currentIdx + ((keyCode == SDLK_RIGHTBRACKET) ? 1 : -1), 0, 4);
            engine::world::setOrbitalWarpRate(worldState, kWarpLadder[nextIdx]);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_PERIOD) {
            worldState.isSimulationPaused = true;
            worldState.pendingSingleStepCount += 1U;
        } else if (keyCode == SDLK_R) {
            engine::world::resetSimulationWorld(worldState);
        } else if (keyCode == SDLK_F) {
            worldState.cameraState.isWalkModeEnabled = !worldState.cameraState.isWalkModeEnabled;
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
        const bool pointerLocked = SDL_GetWindowRelativeMouseMode(mainWindow);
        const int rmlButtonIndex = (event.button.button == SDL_BUTTON_LEFT) ? 0 : 1;
        const bool hudConsumedClick =
            !pointerLocked &&
            diagnosticOverlay.processMouseButtonDown(event.button.x, event.button.y, rmlButtonIndex);
        if (!hudConsumedClick) {
            if (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
                if (event.button.button == SDL_BUTTON_LEFT) {
                    inputState.surfaceLeftMouseDragging = true;
                }
                if (!pointerLocked) {
                    SDL_SetWindowRelativeMouseMode(mainWindow, true);
                }
            } else if (event.button.button == SDL_BUTTON_LEFT) {
                inputState.globeLeftMouseDragging = true;
                inputState.globeDragAccumulatedPixels = 0.0f;
            }
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_BUTTON_UP) {
        const bool pointerLocked = SDL_GetWindowRelativeMouseMode(mainWindow);
        const int rmlButtonIndex = (event.button.button == SDL_BUTTON_LEFT) ? 0 : 1;
        const bool hudConsumedRelease =
            !pointerLocked &&
            diagnosticOverlay.processMouseButtonUp(event.button.x, event.button.y, rmlButtonIndex);
        if (event.button.button == SDL_BUTTON_LEFT) {
            inputState.surfaceLeftMouseDragging = false;
        }
        if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe &&
            event.button.button == SDL_BUTTON_LEFT) {
            const bool wasCleanClick =
                !hudConsumedRelease && inputState.globeLeftMouseDragging && (inputState.globeDragAccumulatedPixels <= 4.0f);
            inputState.globeLeftMouseDragging = false;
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
                    applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
                }
            }
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        inputState.pointerNormalizedX = event.motion.x / static_cast<float>(std::max(logicalWidth, 1));
        inputState.pointerNormalizedY = event.motion.y / static_cast<float>(std::max(logicalHeight, 1));
        if (!SDL_GetWindowRelativeMouseMode(mainWindow)) {
            diagnosticOverlay.processMouseMotion(event.motion.x, event.motion.y);
        }

        if (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
            if (SDL_GetWindowRelativeMouseMode(mainWindow) || inputState.surfaceLeftMouseDragging) {
                worldState.cameraState.surfaceYawRadians += event.motion.xrel * kMouseLookSensitivityRadiansPerPixel;
                worldState.cameraState.surfacePitchRadians = std::clamp(
                    worldState.cameraState.surfacePitchRadians - event.motion.yrel * kMouseLookSensitivityRadiansPerPixel,
                    -kMaximumPitchRadians,
                    kMaximumPitchRadians
                );
            }
        } else if (inputState.globeLeftMouseDragging) {
            inputState.globeDragAccumulatedPixels += std::hypot(event.motion.xrel, event.motion.yrel);
            const float altitudeRatio = std::max(
                0.08f,
                (worldState.cameraState.orbitalDistanceUnits - kOrbitalGlobeRenderRadius) / kOrbitalGlobeRenderRadius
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
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
            worldState.cameraState.orbitalDistanceUnits = std::clamp(
                worldState.cameraState.orbitalDistanceUnits * std::pow(0.90f, event.wheel.y),
                11.8f,
                65.0f
            );
        } else if (!worldState.cameraState.isWalkModeEnabled) {
            // On macOS, holding Shift while scrolling turns vertical wheel.y into horizontal wheel.x.
            const float wheelDelta =
                (std::abs(event.wheel.y) > 1.0e-5f) ? event.wheel.y : event.wheel.x;
            if (std::abs(wheelDelta) > 1.0e-5f) {
                const float clampedDelta = std::clamp(wheelDelta, -4.0f, 4.0f);
                const float speedMultiplier = std::pow(1.35f, clampedDelta);
                worldState.cameraState.surfaceMoveSpeedMetersPerSecond = std::clamp(
                    worldState.cameraState.surfaceMoveSpeedMetersPerSecond * speedMultiplier,
                    2.0f,
                    25000.0f
                );
            }
        }
    }
}

void applySurfaceKeyboardMovement(
    SDL_Window* /*mainWindow*/,
    engine::world::SimulationWorldState& worldState,
    double frameDeltaSeconds
) {
    if (worldState.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        return;
    }
    const bool* keyboardState = SDL_GetKeyboardState(nullptr);
    const bool isSprinting = keyboardState[SDL_SCANCODE_LSHIFT] || keyboardState[SDL_SCANCODE_RSHIFT];
    float baseSpeed = worldState.cameraState.surfaceWalkSpeedMetersPerSecond;
    if (!worldState.cameraState.isWalkModeEnabled) {
        // Scale Fly speed smoothly with altitude so players can cruise near ground AND soar into space seamlessly.
        const float altitudeAboveDatum = std::max(0.0f, worldState.cameraState.surfacePositionMeters.y);
        const float altitudeAutoSpeed = altitudeAboveDatum * 0.65f;
        baseSpeed = std::max(worldState.cameraState.surfaceMoveSpeedMetersPerSecond, altitudeAutoSpeed);
    }
    const float sprintMultiplier = isSprinting ? (worldState.cameraState.isWalkModeEnabled ? 5.0f : 4.0f) : 1.0f;
    const float perFrameCap =
        (!worldState.cameraState.isWalkModeEnabled && worldState.cameraState.surfacePositionMeters.y > 40000.0f)
            ? 250000.0f
            : ((!worldState.cameraState.isWalkModeEnabled && worldState.cameraState.surfacePositionMeters.y > 2000.0f)
                   ? 3000.0f
                   : 350.0f);
    const float travelMeters = std::min(
        baseSpeed * sprintMultiplier * static_cast<float>(frameDeltaSeconds),
        perFrameCap
    );

    const glm::vec3 forwardDirection = engine::camera::computeSurfaceForwardDirection(worldState.cameraState);
    const glm::vec3 horizontalForward = glm::normalize(glm::vec3{forwardDirection.x, 0.0f, forwardDirection.z});
    const glm::vec3 rightDirection = glm::normalize(glm::cross(horizontalForward, glm::vec3{0.0f, 1.0f, 0.0f}));
    const glm::vec3 moveForward = worldState.cameraState.isWalkModeEnabled ? horizontalForward : forwardDirection;

    glm::vec3 displacement{0.0f, 0.0f, 0.0f};
    if (keyboardState[SDL_SCANCODE_W] || keyboardState[SDL_SCANCODE_UP]) displacement += moveForward * travelMeters;
    if (keyboardState[SDL_SCANCODE_S] || keyboardState[SDL_SCANCODE_DOWN]) displacement -= moveForward * travelMeters;
    if (keyboardState[SDL_SCANCODE_D] || keyboardState[SDL_SCANCODE_RIGHT]) displacement += rightDirection * travelMeters;
    if (keyboardState[SDL_SCANCODE_A] || keyboardState[SDL_SCANCODE_LEFT]) displacement -= rightDirection * travelMeters;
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

} // namespace derivean::application::input
