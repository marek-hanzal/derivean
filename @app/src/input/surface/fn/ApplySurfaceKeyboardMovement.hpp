#pragma once

#include "input/type/DesktopInputState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL.h>

namespace derivean::application::input {

void cancelSurfaceSpaceInput(DesktopInputState& inputState) noexcept;
// Applies continuous 1:1 original DeRivean Walk/Jump/Collision or Fly locomotion and smooth Z zoom (#110).
void applySurfaceKeyboardMovement(
    SDL_Window* mainWindow,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    double frameDeltaSeconds
);

} // namespace derivean::application::input
