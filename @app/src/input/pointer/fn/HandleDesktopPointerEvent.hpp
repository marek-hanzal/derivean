#pragma once

#include "input/fn/DesktopInputHandler.hpp"

namespace derivean::application::input {

void handleDesktopPointerEvent(
    const SDL_Event& event,
    SDL_Window* mainWindow,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    const DesktopViewport& viewport
);

} // namespace derivean::application::input
