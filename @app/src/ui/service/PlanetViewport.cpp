#include "ui/service/DiagnosticHud.hpp"

#include "planet/service/PlanetControl.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::application::ui {

SDL_Rect planetViewport(std::uint32_t widthPixels, std::uint32_t heightPixels, float density, bool panelVisible,
                        bool fullViewport) noexcept {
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

SDL_Rect DiagnosticHud::planetViewport() const noexcept {
    const bool fullViewport =
        panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen && !panelVisibility_.setupVisible;
    return ui::planetViewport(viewportWidthPixels_, viewportHeightPixels_, displayDensityScale_,
                              panelVisibility_.helpVisible ||
                                  (planet_ ? planet_->inspectorVisible() : panelVisibility_.inspectorVisible),
                              fullViewport);
}

} // namespace derivean::application::ui
