#pragma once

#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-rock-formations/schema/RockFormationTileKey.hpp"
#include "surface-rock-formations/schema/RockFormationTileMesh.hpp"

namespace derivean::engine::surfaceRockFormations {

// Builds a single watertight chart-aligned 16 m x 16 m dual-contoured 3D rock-formation tile mesh with a 1-cell
// horizontal ghost apron, 3-iteration Hermite bisection, creased normals, 3-tap analytical overhang AO, and USGS v7
// surface optics shared identically by GPU rendering and Jolt collision.
[[nodiscard]] RockFormationTileMesh buildRockFormationTileMesh(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const RockFormationTileKey& tileKey,
    const surfaceExplorer::SingleDelaunayTriangleRegion* sharedSingleTriangle = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters = nullptr);

} // namespace derivean::engine::surfaceRockFormations
