#pragma once

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"

namespace derivean::render::world {

// Populates the geothermal heat flux (mW/m^2) and mantle potential temperature (K) diagnostic
// layers on surfaceMap from the authoritative secular thermal state. Uses 1:1 copy on matching
// grids, area-weighted conservative aggregation when coarsening (preserving flux * area totals),
// and barycentric interpolation when refining. Also refreshes gradient vector/edge overlays.
void attachSecularThermalLayers(
    const simulation::secularThermal::SecularThermalPlanetState& secularState,
    engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
    PlanetSurfaceMap& surfaceMap
);

// Refreshes gradient vector and edge overlays on surfaceMap for activeOverlayMode without
// re-interpolating or re-coloring the underlying layer arrays.
void refreshPlanetSurfaceMapGradientOverlays(
    engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
    PlanetSurfaceMap& surfaceMap
);

} // namespace derivean::render::world
