#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

namespace derivean::render::world {

void clearTectonicPlateLayers(PlanetSurfaceMap& surfaceMap);

void attachTectonicPlateLayers(const simulation::secularThermal::SecularThermalPlanetState& secularState,
                               PlanetSurfaceMap& surfaceMap);

void populateTectonicPlateOverlays(const simulation::sphere::VoronoiSphereGrid& grid, PlanetSurfaceMap& surfaceMap);

void populateLithosphereStressOverlays(const simulation::sphere::VoronoiSphereGrid& grid, PlanetSurfaceMap& surfaceMap);

} // namespace derivean::render::world
