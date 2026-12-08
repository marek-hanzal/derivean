#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include "input/surface/fn/ApplySurfaceKeyboardMovement.hpp"
#include "input/keyboard/fn/HandleDesktopKeyboardEvent.hpp"
#include "input/pointer/fn/HandleDesktopPointerEvent.hpp"
#include "input/viewport/fn/HandleDesktopViewportEvent.hpp"

namespace derivean::application::input {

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
        handleDesktopViewportEvent(
            event.window, mainWindow, diagnosticOverlay, worldState.cameraState, inputState, viewport
        );
        return;
    }
    if (event.type == SDL_EVENT_KEY_DOWN || event.type == SDL_EVENT_KEY_UP) {
        handleDesktopKeyboardEvent(event.key, mainWindow, worldState, inputState, currentWallClockSeconds);
        return;
    }
    handleDesktopPointerEvent(event, mainWindow, diagnosticOverlay, worldState, inputState, viewport);
    if (const auto timeControl = diagnosticOverlay.consumePendingTimeControl();
        timeControl && worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
        using TimeAction = orbit::DesktopTimeControl::Action;
        switch (timeControl->action) {
            case TimeAction::Live:
                worldState.isSimulationPaused = false;
                break;
            case TimeAction::Pause:
                worldState.isSimulationPaused = true;
                break;
            case TimeAction::Stop:
                engine::world::stopOrbitalTimeJump(worldState);
                break;
            case TimeAction::Jump:
                engine::world::queueOrbitalTimeWarpDuration(worldState, timeControl->durationSeconds);
                break;
        }
    }
}

} // namespace derivean::application::input
