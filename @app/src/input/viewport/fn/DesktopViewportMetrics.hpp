#pragma once

#include "device/fn/WindowViewportMetrics.hpp"
#include "input/schema/DesktopViewport.hpp"

namespace derivean::application::input {

[[nodiscard]] inline std::optional<DesktopViewport> readDesktopViewport(SDL_Window* window) noexcept {
    return render::device::readWindowViewport(window);
}

[[nodiscard]] inline float computeWindowPixelDensity(const DesktopViewport& viewport) noexcept {
    return render::device::computeWindowPixelDensity(viewport);
}

} // namespace derivean::application::input
