#pragma once

#include "input/type/DesktopInputState.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "camera/type/CameraState.hpp"

#include <SDL3/SDL_events.h>

namespace derivean::application::input {

void constrainFlatMapLatitude(engine::camera::CameraState& camera, float viewportAspectRatio) noexcept;

void invalidateOrbitalPointerPicking(DesktopInputState& inputState) noexcept;

void applyOrbitalPointerDrag(
    engine::camera::CameraState& camera,
    const SDL_MouseMotionEvent& motion,
    float windowWidth,
    float windowHeight,
    float aspectRatio
);

void applyOrbitalScroll(engine::camera::CameraState& camera, float wheelDelta, float aspectRatio);

} // namespace derivean::application::input
