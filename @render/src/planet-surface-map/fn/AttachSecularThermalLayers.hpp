#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"

namespace derivean::render::world {

// Populates the geothermal heat flux (mW/m^2) and mantle potential temperature (K) diagnostic
// layers on surfaceMap from the authoritative secular thermal state. Uses 1:1 copy on matching
// grids (2,562 -> 2,562) and barycentric refinement on finer grids (2,562 -> 10,242).
void attachSecularThermalLayers(const simulation::secularThermal::SecularThermalPlanetState& secularState,
                                engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
                                PlanetSurfaceMap& surfaceMap);

// Refreshes gradient vector and edge overlays on surfaceMap for activeOverlayMode without
// re-interpolating or re-coloring the underlying layer arrays.
void refreshPlanetSurfaceMapGradientOverlays(engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
                                             PlanetSurfaceMap& surfaceMap);

} // namespace derivean::render::world
