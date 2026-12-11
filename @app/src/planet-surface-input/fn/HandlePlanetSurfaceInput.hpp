#pragma once

#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"

#include <SDL3/SDL_events.h>
#include <optional>

namespace derivean::application::ui {
class DiagnosticHud;
}

namespace derivean::application {

[[nodiscard]] bool handleHudVisibility(const SDL_Event& event, ui::DiagnosticHud& inspector);

[[nodiscard]] std::optional<orbit::DesktopTimeControl> handlePlanetSurfaceInput(
    const SDL_Event& event, SDL_Window* window, ui::DiagnosticHud& inspector,
    engine::surfaceExplorer::SurfaceExplorer& explorer, PlanetSurfaceInput& input, bool navigationOpen = false);

[[nodiscard]] engine::surfaceExplorer::SurfaceMotion readPlanetSurfaceMotion(PlanetSurfaceInput& input) noexcept;

} // namespace derivean::application
