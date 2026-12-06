#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "input/type/DesktopInputState.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL.h>

namespace derivean::application::input {

float computeDisplayPixelScale(SDL_Window* window) noexcept;
void applyViewModePointerCapture(SDL_Window* window, engine::camera::ViewMode viewMode) noexcept;

// Processes a single polled SDL desktop event (window resize, keyboard shortcuts, HUD clicks, globe orbit/land, mouse look).
void handleDesktopEvent(
    const SDL_Event& event,
    SDL_Window* mainWindow,
    render::device::GraphicsDevice& graphicsDevice,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    int logicalWidth,
    int logicalHeight,
    double currentWallClockSeconds
);

// Applies continuous WASD / Fly surface camera movement when relative mouse mode is active.
void applySurfaceKeyboardMovement(
    SDL_Window* mainWindow,
    engine::world::SimulationWorldState& worldState,
    double frameDeltaSeconds
);

} // namespace derivean::application::input
