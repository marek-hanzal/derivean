#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-surface-relief/schema/RegionalSurfaceRelief.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>

namespace derivean::render::world {

// Projects the current planetary cooling and relief fields onto an arbitrary-resolution SCVT
// VoronoiSphereGrid (e.g. 2,562 or 10,242 cells) via spherical Delaunay barycentric interpolation.
// Pass populateDefaultOverlays=false when attachSecularThermalLayers will immediately populate overlays once.
[[nodiscard]] PlanetSurfaceMap buildProjectedPlanetSurfaceMap(
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> targetGrid,
    const simulation::postImpact::PostImpactPlanetCooling& cooling,
    const engine::surfaceExplorer::RegionalSurfaceRelief& relief, std::uint64_t visualRevision = 0U,
    bool populateDefaultOverlays = true);

} // namespace derivean::render::world
