#pragma once

#include "input/type/DesktopInputState.hpp"
#include "camera/type/CameraState.hpp"

#include <SDL3/SDL_events.h>

namespace derivean::application::input {

void applySurfacePointerLook(
    engine::camera::CameraState& camera,
    const DesktopInputState& inputState,
    const SDL_MouseMotionEvent& motion
);

void applySurfaceScroll(engine::camera::CameraState& camera, const SDL_MouseWheelEvent& wheel);

} // namespace derivean::application::input
