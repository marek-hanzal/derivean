#include "input/pointer/fn/HandleDesktopPointerEvent.hpp"

#include "input/pointer/fn/ApplyViewModePointerCapture.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "input/orbit/fn/OrbitalPointerControls.hpp"
#include "input/surface/fn/SurfacePointerControls.hpp"
#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::input {

void applyViewModePointerCapture(SDL_Window* window, engine::camera::ViewMode viewMode) noexcept {
    const bool shouldLockPointer = (viewMode == engine::camera::ViewMode::SurfaceVoxels);
    SDL_SetWindowRelativeMouseMode(window, shouldLockPointer);
}

void handleDesktopPointerEvent(
    const SDL_Event& event,
    SDL_Window* mainWindow,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    const DesktopViewport& viewport
) {
    const float windowWidth = static_cast<float>(viewport.windowWidth);
    const float windowHeight = static_cast<float>(viewport.windowHeight);
    const float aspectRatio = computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight);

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
                applyOrbitalLandingClick(
                    worldState, inputState, mainWindow, normalizedX, normalizedY, aspectRatio
                );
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
                applySurfacePointerLook(worldState.cameraState, inputState, event.motion);
            }
        } else if (inputState.globeLeftMouseDragging) {
            applyOrbitalPointerDrag(
                worldState.cameraState, inputState, event.motion, windowWidth, windowHeight, aspectRatio
            );
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
            applyOrbitalScroll(worldState.cameraState, event.wheel.y, aspectRatio);
        } else if (!worldState.cameraState.isWalkModeEnabled) {
            applySurfaceScroll(worldState.cameraState, event.wheel);
        }
    }
}

} // namespace derivean::application::input
