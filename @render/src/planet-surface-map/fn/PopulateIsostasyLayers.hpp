#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"

namespace derivean::render::world {

void clearIsostasyLayers(PlanetSurfaceMap& surfaceMap);

void attachIsostasyLayers(const simulation::secularThermal::SecularThermalPlanetState& secularState,
                          PlanetSurfaceMap& surfaceMap);

} // namespace derivean::render::world
