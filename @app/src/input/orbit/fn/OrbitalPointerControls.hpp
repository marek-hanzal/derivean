#pragma once

#include "input/fn/DesktopInputHandler.hpp"

namespace derivean::application::input {

void constrainFlatMapLatitude(engine::camera::CameraState& camera, float viewportAspectRatio) noexcept;

void invalidateOrbitalPointerPicking(DesktopInputState& inputState) noexcept;

void applyOrbitalLandingClick(
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    SDL_Window* mainWindow,
    float normalizedX,
    float normalizedY,
    float aspectRatio
);

void applyOrbitalPointerDrag(
    engine::camera::CameraState& camera,
    DesktopInputState& inputState,
    const SDL_MouseMotionEvent& motion,
    float windowWidth,
    float windowHeight,
    float aspectRatio
);

void applyOrbitalScroll(engine::camera::CameraState& camera, float wheelDelta, float aspectRatio);

} // namespace derivean::application::input
