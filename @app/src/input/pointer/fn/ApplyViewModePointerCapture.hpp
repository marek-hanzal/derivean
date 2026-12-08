#pragma once

#include "camera/type/ViewMode.hpp"
#include <SDL3/SDL.h>

namespace derivean::application::input {

void applyViewModePointerCapture(SDL_Window* window, engine::camera::ViewMode viewMode) noexcept;

} // namespace derivean::application::input
