#pragma once

#include "input/fn/DesktopInputHandler.hpp"

namespace derivean::application::input {

void handleDesktopViewportEvent(
    const SDL_WindowEvent& event,
    SDL_Window* mainWindow,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::camera::CameraState& camera,
    DesktopViewport& viewport
);

} // namespace derivean::application::input
