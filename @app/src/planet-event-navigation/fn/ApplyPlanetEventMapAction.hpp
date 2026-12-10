#pragma once

#include "planet-event-map/schema/PlanetEventMapAction.hpp"
#include "planet-event/schema/PlanetEvent.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

#include <SDL3/SDL_mouse.h>
#include <algorithm>
#include <span>

namespace derivean::application {

// Returns true when the active surface chart changed.
[[nodiscard]] inline bool applyPlanetEventMapAction(const PlanetEventMapAction& action,
                                                    std::span<const engine::planetEvent::PlanetEvent> events,
                                                    SDL_Window* window, SurfaceNavigation& navigation,
                                                    PlanetSurfaceInput& controls,
                                                    engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                    double radiusMeters, float aspectRatio) {
    if (!navigation.opened) {
        return false;
    }
    const auto event = std::ranges::find(events, action.identifier, &engine::planetEvent::PlanetEvent::identifier);
    if (event == events.end()) {
        return false;
    }
    if (action.kind == PlanetEventMapAction::Kind::Focus) {
        centerSurfaceNavigationOn(navigation.camera, event->surfaceDirection, aspectRatio);
        return false;
    }

    explorer = engine::surfaceExplorer::relocateSurfaceExplorer(explorer, event->surfaceDirection, radiusMeters);
    navigation.opened = false;
    navigation.pressedAt.reset();
    navigation.lastClickPositionPixels.reset();
    navigation.pickedSurfaceDirection.reset();
    controls.lookCaptured = SDL_SetWindowRelativeMouseMode(window, true);
    return true;
}

} // namespace derivean::application
