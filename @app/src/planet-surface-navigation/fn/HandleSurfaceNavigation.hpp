#pragma once

#include "input/schema/DesktopViewport.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <SDL3/SDL_events.h>
#include <SDL3/SDL_video.h>

namespace derivean::world {
struct MaterialInventory;
}

namespace derivean::application::ui {
class DiagnosticHud;
}

namespace derivean::application {

inline bool isGlobeExitLocked(PlanetSessionStage stage) {
    return stage == PlanetSessionStage::Generating || stage == PlanetSessionStage::ChooseLanding;
}

void setSurfaceNavigationOpen(bool opened, SDL_Window* window, SurfaceNavigation& navigation,
                              PlanetSurfaceInput& controls, const engine::surfaceExplorer::SurfaceExplorer& explorer,
                              double radiusMeters, float aspectRatio);

[[nodiscard]] bool handleSurfaceNavigation(const SDL_Event& event, SDL_Window* window,
                                           const input::DesktopViewport& viewport, ui::DiagnosticHud& inspector,
                                           SurfaceNavigation& navigation, PlanetSurfaceInput& controls,
                                           engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                           bool allowRelocation = true,
                                           const world::MaterialInventory* inventory = nullptr);

} // namespace derivean::application
