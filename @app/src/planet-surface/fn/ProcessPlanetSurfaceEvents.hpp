#pragma once

#include "input/service/DesktopEventQueue.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"

namespace derivean::application {

// Drains pending SDL events and HUD control actions, updating navigation, explorer shortcuts, and timeline requests.
void processPlanetSurfaceEvents(
    PlanetSurfaceSessionState& session,
    input::DesktopEventQueue& events
);

} // namespace derivean::application
