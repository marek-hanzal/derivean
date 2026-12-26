#pragma once

#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-clutter/schema/SurfaceClutterTileData.hpp"
#include "surface-clutter/schema/SurfaceClutterTileKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"

namespace derivean::engine::surfaceClutter {

// Deterministically scatters physically volume-bounded geological clutter instances across one planet-fixed tile
// (tier 0 = 16 m near cobbles/scree/pebble clusters; tier 1 = 32 m macro boulders/talus blocks/cliff slabs).
// Guarantees 22-34% normal-aligned basal burial, zero placement inside active 3D rock formations, deep oceans, molten
// surfaces, steep > 42 deg walls, or pure sand/glacier sheets, and strict bit-exact determinism from planetSeed.
[[nodiscard]] SurfaceClutterTileData generateSurfaceClutterTile(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const SurfaceClutterTileKey& tileKey,
    const surfaceExplorer::SingleDelaunayTriangleRegion* sharedSingleTriangle = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters = nullptr);

} // namespace derivean::engine::surfaceClutter
