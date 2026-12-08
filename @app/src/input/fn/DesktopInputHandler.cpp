// Cohesive SDL3 desktop event router for window metrics, orbital map selection and panning, surface gestures and camera controls, and time-warp shortcuts (489 lines).
#include "input/fn/DesktopInputHandler.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::input {

namespace {

constexpr float kMouseLookSensitivityRadiansPerPixel = 0.0024f;
constexpr float kMaximumPitchRadians = 1.54f;
constexpr double kDoubleSpaceWindowSeconds = 0.280;
constexpr double kSecondsPerDay = 86400.0;
constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;

void invalidateOrbitalPointerPicking(DesktopInputState& inputState) noexcept {
    inputState.orbitalLandingPointer.reset();
    ++inputState.orbitalPointerGeneration;
}

void constrainFlatMapLatitude(engine::camera::CameraState& camera, float viewportAspectRatio) noexcept {
    const auto projectionScale = engine::globe::computeOrbitalFlatMapScale(viewportAspectRatio, camera.orbitalFlatZoom);
    camera.orbitalFlatCenterLatRadians = engine::globe::clampOrbitalFlatMapCenterLatitude(
        camera.orbitalFlatCenterLatRadians, projectionScale.y
    );
}

void toggleSurfaceLocomotionMode(
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState
) noexcept {
    worldState.cameraState.isWalkModeEnabled = !worldState.cameraState.isWalkModeEnabled;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    cancelSurfaceSpaceInput(inputState);
}

} // namespace

std::optional<DesktopViewport> readDesktopViewport(SDL_Window* window) noexcept {
    int windowWidth = 0;
    int windowHeight = 0;
    int pixelWidth = 0;
    int pixelHeight = 0;
    if (!SDL_GetWindowSize(window, &windowWidth, &windowHeight) ||
        !SDL_GetWindowSizeInPixels(window, &pixelWidth, &pixelHeight)) {
        return std::nullopt;
    }
    if (std::min({windowWidth, windowHeight, pixelWidth, pixelHeight}) <= 0) {
        SDL_SetError("Window or drawable size is empty");
        return std::nullopt;
    }
    return DesktopViewport{
        windowWidth, windowHeight,
        static_cast<std::uint32_t>(pixelWidth), static_cast<std::uint32_t>(pixelHeight),
    };
}

float computeWindowPixelDensity(const DesktopViewport& viewport) noexcept {
    return static_cast<float>(viewport.pixelWidth) / static_cast<float>(viewport.windowWidth);
}

float computeDrawableAspectRatio(std::uint32_t pixelWidth, std::uint32_t pixelHeight) noexcept {
    return static_cast<float>(pixelWidth) / static_cast<float>(std::max(pixelHeight, 1U));
}

glm::vec2 computeNormalizedDesktopPointerPosition(
    const DesktopInputState& inputState, const DesktopViewport& viewport
) noexcept {
    if (inputState.pointerOutsideWindow) {
        return glm::vec2{-1.0f, -1.0f};
    }
    if (!inputState.pointerPositionInWindow) {
        return glm::vec2{0.5f, 0.5f};
    }
    return *inputState.pointerPositionInWindow /
        glm::vec2{static_cast<float>(viewport.windowWidth), static_cast<float>(viewport.windowHeight)};
}

void applyViewModePointerCapture(SDL_Window* window, engine::camera::ViewMode viewMode) noexcept {
    const bool shouldLockPointer = (viewMode == engine::camera::ViewMode::SurfaceVoxels);
    SDL_SetWindowRelativeMouseMode(window, shouldLockPointer);
}

void cancelSurfaceSpaceInput(DesktopInputState& inputState) noexcept {
    inputState.lastSurfaceSpacePressTimestampSeconds.reset();
    inputState.jumpQueued = false;
}

void handleDesktopEvent(
    const SDL_Event& event,
    SDL_Window* mainWindow,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    DesktopViewport& viewport,
    double currentWallClockSeconds
) {
    if (event.type == SDL_EVENT_QUIT) {
        inputState.applicationRunning = false;
        return;
    }

    // SDL_EventType defines keyboard focus loss for each window (docs/credits.md).
    if (event.type == SDL_EVENT_WINDOW_FOCUS_LOST && event.window.windowID == SDL_GetWindowID(mainWindow)) {
        cancelSurfaceSpaceInput(inputState);
        return;
    }

    if (event.type == SDL_EVENT_WINDOW_MOUSE_LEAVE && event.window.windowID == SDL_GetWindowID(mainWindow)) {
        inputState.pointerOutsideWindow = true;
    }

    const bool windowSizeChanged = event.type == SDL_EVENT_WINDOW_RESIZED;
    const bool pixelSizeChanged = event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED;
    const bool displayScaleChanged = event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED;
    if (windowSizeChanged || pixelSizeChanged || displayScaleChanged) {
        if (event.window.windowID != SDL_GetWindowID(mainWindow)) {
            return;
        }
        if (windowSizeChanged || pixelSizeChanged) {
            if (event.window.data1 <= 0 || event.window.data2 <= 0) {
                return;
            }
            if (windowSizeChanged) {
                viewport.windowWidth = event.window.data1;
                viewport.windowHeight = event.window.data2;
            } else {
                viewport.pixelWidth = static_cast<std::uint32_t>(event.window.data1);
                viewport.pixelHeight = static_cast<std::uint32_t>(event.window.data2);
            }
        }
        if ((pixelSizeChanged || displayScaleChanged) && worldState.cameraState.orbitalFlatMapEnabled) {
            constrainFlatMapLatitude(
                worldState.cameraState, computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight)
            );
        }
        diagnosticOverlay.resizeViewport(
            viewport.pixelWidth, viewport.pixelHeight, computeWindowPixelDensity(viewport)
        );
        return;
    }

    const float windowWidth = static_cast<float>(viewport.windowWidth);
    const float windowHeight = static_cast<float>(viewport.windowHeight);
    const float aspectRatio = computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight);

    if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
        const SDL_Keycode keyCode = event.key.key;
        const auto previousViewMode = worldState.activeViewMode;
        if (keyCode == SDLK_ESCAPE) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                invalidateOrbitalPointerPicking(inputState);
                engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
                applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
            } else if (SDL_GetWindowRelativeMouseMode(mainWindow)) {
                SDL_SetWindowRelativeMouseMode(mainWindow, false);
            } else {
                inputState.applicationRunning = false;
            }
        } else if (keyCode == SDLK_TAB) {
            invalidateOrbitalPointerPicking(inputState);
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
            } else if (
                inputState.lastSurfaceSpacePressTimestampSeconds &&
                currentWallClockSeconds - *inputState.lastSurfaceSpacePressTimestampSeconds <= kDoubleSpaceWindowSeconds
            ) {
                toggleSurfaceLocomotionMode(worldState, inputState);
            } else {
                inputState.lastSurfaceSpacePressTimestampSeconds = currentWallClockSeconds;
                if (worldState.cameraState.isWalkModeEnabled) {
                    inputState.jumpQueued = true;
                }
            }
        } else if (keyCode == SDLK_Z) {
            inputState.zoomHeld = true;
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
        } else if (keyCode == SDLK_6) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 100.0 * kSecondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_7) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 1000.0 * kSecondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_8) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 100000.0 * kSecondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_9) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 1000000.0 * kSecondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_LEFTBRACKET || keyCode == SDLK_RIGHTBRACKET) {
            constexpr double kWarpLadder[9] = {
                0.0,
                kSecondsPerDay,
                kSecondsPerJulianYear / 12.0,
                kSecondsPerJulianYear,
                10.0 * kSecondsPerJulianYear,
                100.0 * kSecondsPerJulianYear,
                1000.0 * kSecondsPerJulianYear,
                100000.0 * kSecondsPerJulianYear,
                1000000.0 * kSecondsPerJulianYear,
            };
            int currentLadderIndex = 0;
            for (int ladderIndex = 0; ladderIndex < 9; ++ladderIndex) {
                if (worldState.orbitalWarpRateSecondsPerRealSecond >= kWarpLadder[ladderIndex] - 1.0) {
                    currentLadderIndex = ladderIndex;
                }
            }
            const int nextLadderIndex =
                std::clamp(currentLadderIndex + ((keyCode == SDLK_RIGHTBRACKET) ? 1 : -1), 0, 8);
            engine::world::setOrbitalWarpRate(worldState, kWarpLadder[nextLadderIndex]);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_M) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                const bool reverseCycle = (event.key.mod & SDL_KMOD_SHIFT) != 0;
                worldState.cameraState.orbitalDiagnosticOverlayMode =
                    engine::camera::cycleActiveOrbitalDiagnosticOverlayMode(
                        worldState.cameraState.orbitalDiagnosticOverlayMode,
                        reverseCycle
                    );
            }
        } else if (keyCode == SDLK_PERIOD) {
            worldState.isSimulationPaused = true;
            worldState.pendingSingleStepCount += 1U;
        } else if (keyCode == SDLK_R) {
            invalidateOrbitalPointerPicking(inputState);
            engine::world::resetSimulationWorld(worldState);
        } else if (keyCode == SDLK_U) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                worldState.cameraState.orbitalUnlitEnabled = !worldState.cameraState.orbitalUnlitEnabled;
            }
        } else if (keyCode == SDLK_F) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                invalidateOrbitalPointerPicking(inputState);
                worldState.cameraState.orbitalFlatMapEnabled = !worldState.cameraState.orbitalFlatMapEnabled;
                if (!worldState.cameraState.orbitalFlatMapEnabled) {
                    worldState.cameraState.orbitalFlatZoom = 1.0f;
                    worldState.cameraState.orbitalFlatCenterLatRadians = 0.0f;
                }
            } else {
                toggleSurfaceLocomotionMode(worldState, inputState);
            }
        }
        // A departure and return can both be handled before the next movement update.
        if (worldState.activeViewMode != previousViewMode) {
            cancelSurfaceSpaceInput(inputState);
        }
        return;
    }

    if (event.type == SDL_EVENT_KEY_UP) {
        if (event.key.key == SDLK_Z) {
            inputState.zoomHeld = false;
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
                const bool shiftHeld = (SDL_GetModState() & SDL_KMOD_SHIFT) != 0;
                if (event.button.button == SDL_BUTTON_LEFT) {
                    if (pointerLocked && shiftHeld) {
                        engine::player::teleportPlayerToCrosshairTarget(worldState);
                    } else {
                        inputState.surfaceLeftMouseDragging = true;
                    }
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
                const float normalizedX = event.button.x / windowWidth;
                const float normalizedY = event.button.y / windowHeight;
                if (worldState.cameraState.orbitalFlatMapEnabled) {
                    const auto globeHit = engine::globe::raycastOrbitalFlatMap(
                        normalizedX,
                        normalizedY,
                        aspectRatio,
                        worldState.cameraState.orbitalFlatCenterLonRadians,
                        worldState.cameraState.orbitalFlatCenterLatRadians,
                        worldState.cameraState.orbitalFlatZoom
                    );
                    if (globeHit.hasValidHit) {
                        engine::world::landAtPlanetDirection(worldState, globeHit.unitDirection);
                        applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
                    }
                } else if (normalizedX >= 0.0f && normalizedX < 1.0f && normalizedY >= 0.0f && normalizedY < 1.0f) {
                    inputState.orbitalLandingPointer = glm::vec2{normalizedX, normalizedY};
                }
            }
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        inputState.pointerOutsideWindow = false;
        inputState.pointerPositionInWindow = glm::vec2{event.motion.x, event.motion.y};
        if (!SDL_GetWindowRelativeMouseMode(mainWindow)) {
            diagnosticOverlay.processMouseMotion(event.motion.x, event.motion.y);
        }

        if (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
            if (SDL_GetWindowRelativeMouseMode(mainWindow) || inputState.surfaceLeftMouseDragging) {
                const float zoomScale = inputState.zoomHeld ? 0.30f : 1.0f;
                worldState.cameraState.surfaceYawRadians +=
                    event.motion.xrel * kMouseLookSensitivityRadiansPerPixel * zoomScale;
                worldState.cameraState.surfacePitchRadians = std::clamp(
                    worldState.cameraState.surfacePitchRadians -
                        event.motion.yrel * kMouseLookSensitivityRadiansPerPixel * zoomScale,
                    -kMaximumPitchRadians,
                    kMaximumPitchRadians
                );
            }
        } else if (inputState.globeLeftMouseDragging) {
            inputState.globeDragAccumulatedPixels += std::hypot(event.motion.xrel, event.motion.yrel);
            if (worldState.cameraState.orbitalFlatMapEnabled) {
                constexpr float halfTurnRadians = std::numbers::pi_v<float>;
                const glm::vec2 projectionScale = engine::globe::computeOrbitalFlatMapScale(
                    aspectRatio,
                    worldState.cameraState.orbitalFlatZoom
                );
                const float horizontalMotion = 2.0f * event.motion.xrel / windowWidth;
                const float verticalMotion = -2.0f * event.motion.yrel / windowHeight;
                const float longitudeMotionRadians =
                    (horizontalMotion / std::max(projectionScale.x, 1.0e-5f)) * halfTurnRadians;
                const float latitudeMotionRadians =
                    (verticalMotion / std::max(projectionScale.y, 1.0e-5f)) * (halfTurnRadians * 0.5f);
                worldState.cameraState.orbitalFlatCenterLonRadians = std::remainder(
                    worldState.cameraState.orbitalFlatCenterLonRadians - longitudeMotionRadians,
                    2.0f * halfTurnRadians
                );
                worldState.cameraState.orbitalFlatCenterLatRadians = engine::globe::clampOrbitalFlatMapCenterLatitude(
                    worldState.cameraState.orbitalFlatCenterLatRadians - latitudeMotionRadians, projectionScale.y
                );
            } else {
                const float altitudeRatio = std::max(
                    0.08f,
                    (worldState.cameraState.orbitalDistanceUnits - engine::globe::orbitalGlobeRenderRadius) /
                        engine::globe::orbitalGlobeRenderRadius
                );
                const float dragRadiansPerPixel =
                    (2.0f * altitudeRatio * std::tan(0.5f * worldState.cameraState.verticalFieldOfViewRadians)) /
                    windowHeight;
                const float orbitScale = dragRadiansPerPixel * 0.85f;
                worldState.cameraState.orbitalAzimuthRadians += event.motion.xrel * orbitScale;
                worldState.cameraState.orbitalElevationRadians = std::clamp(
                    worldState.cameraState.orbitalElevationRadians + event.motion.yrel * orbitScale,
                    -1.48f,
                    1.48f
                );
            }
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
            if (worldState.cameraState.orbitalFlatMapEnabled) {
                worldState.cameraState.orbitalFlatZoom = std::clamp(
                    worldState.cameraState.orbitalFlatZoom * std::pow(1.12f, event.wheel.y),
                    1.0f,
                    8.0f
                );
                constrainFlatMapLatitude(worldState.cameraState, aspectRatio);
            } else {
                worldState.cameraState.orbitalDistanceUnits = std::clamp(
                    worldState.cameraState.orbitalDistanceUnits * std::pow(0.90f, event.wheel.y),
                    11.8f,
                    65.0f
                );
            }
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
    DesktopInputState& inputState,
    double frameDeltaSeconds
) {
    if (worldState.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        cancelSurfaceSpaceInput(inputState);
        return;
    }

    const bool* keys = SDL_GetKeyboardState(nullptr);
    const bool shift = keys[SDL_SCANCODE_LSHIFT] || keys[SDL_SCANCODE_RSHIFT];
    const bool ctrl = keys[SDL_SCANCODE_LCTRL] || keys[SDL_SCANCODE_RCTRL];
    const bool space = keys[SDL_SCANCODE_SPACE];
    const bool flying = !worldState.cameraState.isWalkModeEnabled;

    // 1:1 original DeRivean controls (Input.cpp / Player.cpp):
    // - Walk: WASD move, Shift sprint, Ctrl 2x boost, Space jump, double-Space/F fly.
    // - Fly:  WASD 3D look-vector flight, Space/E ascend, Shift/C/Q descend, Ctrl altitude-scaled turbo boost.
    engine::player::PlayerLocomotionCommand cmd{};
    cmd.forwardInput =
        ((keys[SDL_SCANCODE_W] || keys[SDL_SCANCODE_UP]) ? 1.0f : 0.0f) -
        ((keys[SDL_SCANCODE_S] || keys[SDL_SCANCODE_DOWN]) ? 1.0f : 0.0f);
    cmd.rightInput =
        ((keys[SDL_SCANCODE_D] || keys[SDL_SCANCODE_RIGHT]) ? 1.0f : 0.0f) -
        ((keys[SDL_SCANCODE_A] || keys[SDL_SCANCODE_LEFT]) ? 1.0f : 0.0f);
    cmd.ascendInput = flying
        ? (((space || keys[SDL_SCANCODE_E]) ? 1.0f : 0.0f) -
           ((shift || keys[SDL_SCANCODE_C] || keys[SDL_SCANCODE_Q]) ? 1.0f : 0.0f))
        : ((space ? 1.0f : 0.0f) - (keys[SDL_SCANCODE_C] ? 1.0f : 0.0f));
    cmd.jumpPressed = inputState.jumpQueued && !flying;
    cmd.sprintHeld = shift && !flying;
    cmd.boostHeld = ctrl;
    cmd.zoomHeld = inputState.zoomHeld;
    inputState.jumpQueued = false;

    engine::player::stepPlayerLocomotion(worldState, cmd, frameDeltaSeconds);
}

} // namespace derivean::application::input
