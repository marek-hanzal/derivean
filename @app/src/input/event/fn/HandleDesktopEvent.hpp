#pragma once

#include "input/type/DesktopViewport.hpp"
#include "input/type/DesktopInputState.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL.h>

namespace derivean::application::input {

// Processes a single polled SDL desktop event (window resize, keyboard shortcuts, HUD clicks, globe orbit/land, mouse look).
void handleDesktopEvent(
    const SDL_Event& event,
    SDL_Window* mainWindow,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    DesktopViewport& viewport,
    double currentWallClockSeconds
);

} // namespace derivean::application::input
