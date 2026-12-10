#include "input/viewport/fn/DesktopViewportMetrics.hpp"

#include <algorithm>

namespace derivean::application::input {

std::optional<DesktopViewport> readDesktopViewport(SDL_Window* window) noexcept {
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
    return DesktopViewport{
        windowWidth,
        windowHeight,
        static_cast<std::uint32_t>(pixelWidth),
        static_cast<std::uint32_t>(pixelHeight),
    };
}

float computeWindowPixelDensity(const DesktopViewport& viewport) noexcept {
    return static_cast<float>(viewport.pixelWidth) / static_cast<float>(viewport.windowWidth);
}

float computeDrawableAspectRatio(std::uint32_t pixelWidth, std::uint32_t pixelHeight) noexcept {
    return static_cast<float>(pixelWidth) / static_cast<float>(std::max(pixelHeight, 1U));
}

} // namespace derivean::application::input
