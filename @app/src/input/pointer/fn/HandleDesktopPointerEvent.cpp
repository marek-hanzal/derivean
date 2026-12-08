#include "input/pointer/fn/HandleDesktopPointerEvent.hpp"

#include "input/orbit/fn/OrbitalPointerControls.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::input {

void handleDesktopPointerEvent(
    const SDL_Event& event,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    const DesktopViewport& viewport
) {
    const float aspectRatio = computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight);

    if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
        const bool leftButton = event.button.button == SDL_BUTTON_LEFT;
        const bool consumed = diagnosticOverlay.processMouseButtonDown(event.button.x, event.button.y, leftButton ? 0 : 1);
        if (leftButton && !consumed) {
            inputState.globeLeftMouseDragging = true;
        }
    } else if (event.type == SDL_EVENT_MOUSE_BUTTON_UP) {
        const bool leftButton = event.button.button == SDL_BUTTON_LEFT;
        diagnosticOverlay.processMouseButtonUp(event.button.x, event.button.y, leftButton ? 0 : 1);
        if (leftButton) {
            inputState.globeLeftMouseDragging = false;
        }
    } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
        inputState.pointerOutsideWindow = false;
        inputState.pointerPositionInWindow = glm::vec2{event.motion.x, event.motion.y};
        diagnosticOverlay.processMouseMotion(event.motion.x, event.motion.y);
        if (inputState.globeLeftMouseDragging) {
            applyOrbitalPointerDrag(
                worldState.cameraState, event.motion, static_cast<float>(viewport.windowWidth),
                static_cast<float>(viewport.windowHeight), aspectRatio
            );
        }
    } else if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        applyOrbitalScroll(worldState.cameraState, event.wheel.y, aspectRatio);
    }
}

} // namespace derivean::application::input
