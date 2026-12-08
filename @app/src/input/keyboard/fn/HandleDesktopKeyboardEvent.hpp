#pragma once

#include "input/type/DesktopInputState.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_events.h>

namespace derivean::application::input {

void handleDesktopKeyboardEvent(
    const SDL_KeyboardEvent& event,
    SDL_Window* mainWindow,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    double currentWallClockSeconds
);

} // namespace derivean::application::input
