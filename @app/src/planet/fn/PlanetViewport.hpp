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
    const bool medium = width < pixels(1090);
    const int bottom = fullViewport ? 0 : pixels(40);
    const int side = panelVisible ? pixels(narrow ? 270 : (medium ? 360 : 460)) : 0;
    return {0, 0, std::max(1, width - side), std::max(1, height - bottom)};
}

} // namespace derivean::application
