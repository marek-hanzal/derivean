#pragma once

#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_events.h>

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
