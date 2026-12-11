#pragma once

#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"

namespace derivean::application {

void rejectPlanetTick(PlanetSurfaceSessionState& session);
void completePlanetTick(PlanetSurfaceSessionState& session);

} // namespace derivean::application
