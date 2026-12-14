#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::application::ui {

SDL_Rect DiagnosticHud::planetViewport() const noexcept {
    const auto pixels = [this](int points) {
        return static_cast<int>(std::lround(points * displayDensityScale_));
    };
    const int width = static_cast<int>(viewportWidthPixels_);
    const int height = static_cast<int>(viewportHeightPixels_);
    const bool narrow = width < pixels(768);
    const int top = std::min(pixels(narrow ? 56 : 64), std::max(height - 1, 0));
    const int bottom = pixels(narrow ? 128 : 112);
    const int side = inspectorVisible_ ? pixels(narrow ? 270 : 352) : 0;
    return {0, top, std::max(1, width - side), std::max(1, height - top - bottom)};
}

} // namespace derivean::application::ui
