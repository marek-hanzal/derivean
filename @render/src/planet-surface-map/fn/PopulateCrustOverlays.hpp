#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

namespace derivean::render::world {

void clearCrustLayers(PlanetSurfaceMap& surfaceMap);

void attachCrustLayers(const simulation::secularThermal::SecularThermalPlanetState& secularState,
                       PlanetSurfaceMap& surfaceMap);

void populateCrustOverlays(const simulation::sphere::VoronoiSphereGrid& grid, PlanetSurfaceMap& surfaceMap);

} // namespace derivean::render::world
