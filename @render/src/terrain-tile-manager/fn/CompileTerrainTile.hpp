#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileContentRevision.hpp"

namespace derivean::render::terrainTileManager {

// Compiles ONE atomic terrain tile independently from its spatial footprint, physical ArchetypeLodContext, and
// read-only explorer/relief snapshots (1T == NT bitwise deterministic). Over 95% of tiles take the pure 64x64 curved
// CDLOD heightfield fast path; only near-field LOD 0..2 tiles with active 3D overhangs invoke 3D Dual Contouring.
[[nodiscard]] CompiledTerrainTile compileTerrainTile(const TerrainTileBoundsKey& boundsKey,
                                                     const TerrainTileContentRevision& contentRevision,
                                                     const engine::terrainArchetypes::ArchetypeLodContext& lodContext,
                                                     const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                     const engine::surfaceExplorer::SurfaceRelief& relief,
                                                     double planetRadiusMeters);

} // namespace derivean::render::terrainTileManager
