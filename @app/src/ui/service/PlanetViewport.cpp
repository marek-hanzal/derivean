#include "planet/fn/PlanetViewport.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

SDL_Rect DiagnosticHud::planetViewport() const noexcept {
    const bool fullViewport =
        panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen && !panelVisibility_.setupVisible;
    return computePlanetViewport(viewportWidthPixels_, viewportHeightPixels_, displayDensityScale_,
                                 panelVisibility_.helpVisible ||
                                     (planet_ ? planet_->inspectorVisible() : panelVisibility_.inspectorVisible),
                                 fullViewport);
}

} // namespace derivean::application::ui
