#pragma once
#include <SDL3/SDL_rect.h>
#include <cstddef>

namespace derivean::application::test::hydrostatic {
inline constexpr int surfaceCenter = 184;
inline constexpr int sectionCenter = 492;

inline constexpr int centerRow(std::size_t index) {
    return 282 + 356 * static_cast<int>(index);
}

// Odd dimensions place the origin at the center of a pixel in every view.
inline constexpr SDL_Rect surfaceViewport(std::size_t index) {
    return {surfaceCenter - 132, centerRow(index) - 132, 265, 265};
}

inline constexpr SDL_Rect sectionViewport(std::size_t index) {
    return {sectionCenter - 196, centerRow(index) - 132, 393, 265};
}
} // namespace derivean::application::test::hydrostatic
