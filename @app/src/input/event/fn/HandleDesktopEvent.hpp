#pragma once

#include "input/type/DesktopViewport.hpp"
#include "input/type/DesktopInputState.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL.h>

namespace derivean::application::input {

// Routes desktop resize, keyboard, HUD and orbital camera events.
void handleDesktopEvent(
    const SDL_Event& event,
    SDL_Window* mainWindow,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    DesktopViewport& viewport
);

} // namespace derivean::application::input
