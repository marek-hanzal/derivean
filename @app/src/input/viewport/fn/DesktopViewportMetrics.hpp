#pragma once

#include "input/type/DesktopViewport.hpp"
#include "input/type/DesktopInputState.hpp"
#include <SDL3/SDL.h>
#include <optional>

namespace derivean::application::input {

std::optional<DesktopViewport> readDesktopViewport(SDL_Window* window) noexcept;
float computeWindowPixelDensity(const DesktopViewport& viewport) noexcept;
float computeDrawableAspectRatio(std::uint32_t pixelWidth, std::uint32_t pixelHeight) noexcept;
glm::vec2 computeNormalizedDesktopPointerPosition(
    const DesktopInputState& inputState, const DesktopViewport& viewport
) noexcept;

} // namespace derivean::application::input
