#pragma once

#include "input/fn/DesktopInputHandler.hpp"

namespace derivean::application::input {

void applySurfacePointerLook(
    engine::camera::CameraState& camera,
    const DesktopInputState& inputState,
    const SDL_MouseMotionEvent& motion
);

void applySurfaceScroll(engine::camera::CameraState& camera, const SDL_MouseWheelEvent& wheel);

} // namespace derivean::application::input
