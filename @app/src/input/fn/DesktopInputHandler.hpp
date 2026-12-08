#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "input/type/DesktopInputState.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL.h>

namespace derivean::application::input {

float computeWindowPixelAspectRatio(SDL_Window* window, float fallbackAspectRatio) noexcept;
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

// Applies continuous 1:1 original DeRivean Walk/Jump/Collision or Fly locomotion and smooth Z zoom (#110).
void applySurfaceKeyboardMovement(
    SDL_Window* mainWindow,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    double frameDeltaSeconds
);

} // namespace derivean::application::input
