#pragma once

#include "input/fn/DesktopInputHandler.hpp"

namespace derivean::application::input {

void handleDesktopKeyboardEvent(
    const SDL_KeyboardEvent& event,
    SDL_Window* mainWindow,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    double currentWallClockSeconds
);

} // namespace derivean::application::input
