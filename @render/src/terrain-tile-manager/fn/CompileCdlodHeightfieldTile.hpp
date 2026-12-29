#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"

namespace derivean::render::terrainTileManager {

// Compiles a pure [0, edge] 64x64 (65x65 vertex) curved CDLOD geomorphing heightfield tile with exact coarse LOD L+1
// elevation/normal morph targets and simultaneously extracts the companion 17x17 FluidChannel mesh on water tiles with
// zero redundant SCVT/archetype lookups and zero QEM decimation.
void compileCdlodHeightfieldTile(const TerrainTileBoundsKey& boundsKey,
                                 const engine::terrainArchetypes::ArchetypeLodContext& lodContext,
                                 const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                 const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                 CompiledTerrainTile& compiledOut);

} // namespace derivean::render::terrainTileManager
