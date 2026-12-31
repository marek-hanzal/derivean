#pragma once

#include "device/schema/WindowViewport.hpp"

#include <SDL3/SDL.h>
#include <optional>

namespace derivean::render::device {

[[nodiscard]] std::optional<WindowViewport> readWindowViewport(SDL_Window* window) noexcept;
[[nodiscard]] float computeWindowPixelDensity(const WindowViewport& viewport) noexcept;

} // namespace derivean::render::device
