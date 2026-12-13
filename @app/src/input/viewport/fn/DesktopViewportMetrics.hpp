#pragma once

#include "input/schema/DesktopViewport.hpp"

#include <SDL3/SDL.h>
#include <cstdint>
#include <optional>

namespace derivean::application::input {

std::optional<DesktopViewport> readDesktopViewport(SDL_Window* window) noexcept;
float computeWindowPixelDensity(const DesktopViewport& viewport) noexcept;

} // namespace derivean::application::input
