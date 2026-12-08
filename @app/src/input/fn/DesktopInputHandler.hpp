#pragma once

#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL.h>
#include <optional>

namespace derivean::application::input {

std::optional<DesktopViewport> readDesktopViewport(SDL_Window* window) noexcept;
float computeWindowPixelDensity(const DesktopViewport& viewport) noexcept;
float computeDrawableAspectRatio(std::uint32_t pixelWidth, std::uint32_t pixelHeight) noexcept;
glm::vec2 computeNormalizedDesktopPointerPosition(
    const DesktopInputState& inputState, const DesktopViewport& viewport
) noexcept;
void applyViewModePointerCapture(SDL_Window* window, engine::camera::ViewMode viewMode) noexcept;
void cancelSurfaceSpaceInput(DesktopInputState& inputState) noexcept;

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

// Applies continuous 1:1 original DeRivean Walk/Jump/Collision or Fly locomotion and smooth Z zoom (#110).
void applySurfaceKeyboardMovement(
    SDL_Window* mainWindow,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    double frameDeltaSeconds
);

} // namespace derivean::application::input
