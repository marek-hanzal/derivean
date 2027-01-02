#include "device/fn/WindowViewportMetrics.hpp"

#include <SDL3/SDL_video.h>
#include <algorithm>

namespace derivean::render::device {

std::optional<WindowViewport> readWindowViewport(SDL_Window* window) noexcept {
    int windowWidth = 0;
    int windowHeight = 0;
    int pixelWidth = 0;
    int pixelHeight = 0;
    if (!SDL_GetWindowSize(window, &windowWidth, &windowHeight) ||
        !SDL_GetWindowSizeInPixels(window, &pixelWidth, &pixelHeight)) {
        return std::nullopt;
    }
    if (std::min({windowWidth, windowHeight, pixelWidth, pixelHeight}) <= 0) {
        SDL_SetError("Window or drawable size is empty");
        return std::nullopt;
    }
    return WindowViewport{
        windowWidth,
        windowHeight,
        static_cast<std::uint32_t>(pixelWidth),
        static_cast<std::uint32_t>(pixelHeight),
    };
}

float computeWindowPixelDensity(const WindowViewport& viewport) noexcept {
    return static_cast<float>(viewport.pixelWidth) / static_cast<float>(viewport.windowWidth);
}

} // namespace derivean::render::device
