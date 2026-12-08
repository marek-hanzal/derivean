#pragma once

#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "camera/type/CameraState.hpp"

#include <SDL3/SDL_events.h>

namespace derivean::application::input {

void handleDesktopViewportEvent(
    const SDL_WindowEvent& event,
    SDL_Window* mainWindow,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::camera::CameraState& camera,
    DesktopInputState& inputState,
    DesktopViewport& viewport
);

} // namespace derivean::application::input
