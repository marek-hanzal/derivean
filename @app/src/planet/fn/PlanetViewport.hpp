#pragma once

#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::application {

[[nodiscard]] inline SDL_Rect computePlanetViewport(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                    float density, bool panelVisible, bool fullViewport) noexcept {
    const auto pixels = [density](int points) {
        return static_cast<int>(std::lround(points * density));
    };
    const int width = static_cast<int>(widthPixels);
    const int height = static_cast<int>(heightPixels);
    const bool narrow = width < pixels(768);
    const int top = fullViewport ? 0 : std::min(pixels(narrow ? 36 : 38), std::max(height - 1, 0));
    const int bottom = fullViewport ? 0 : pixels(40);
    const int side = panelVisible ? pixels(narrow ? 270 : 352) : 0;
    return {0, top, std::max(1, width - side), std::max(1, height - top - bottom)};
}

} // namespace derivean::application
