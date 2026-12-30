#include "terrain-tile-manager/fn/CompileTerrainTile.hpp"

#include "terrain-tile-manager/fn/CompileCdlodHeightfieldTile.hpp"

namespace derivean::render::terrainTileManager {

CompiledTerrainTile compileTerrainTile(const TerrainTileBoundsKey& boundsKey,
                                       const TerrainTileContentRevision& contentRevision,
                                       const engine::terrainArchetypes::ArchetypeLodContext& lodContext,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                       const engine::surfaceExplorer::SurfaceRelief& relief,
                                       double planetRadiusMeters) {
    CompiledTerrainTile compiled{
        .boundsKey = boundsKey,
        .contentRevision = contentRevision,
    };
    if (!relief.planetaryCells || !relief.planetaryCells->grid || !(planetRadiusMeters > 0.0) ||
        boundsKey.edgeMeters <= 0) {
        return compiled;
    }

    // Band A (0..150 m) 3D volumetric terrain is evaluated exclusively on GPU by SparseSignedDistanceRenderer;
    // TerrainTileManager compiles strictly CDLOD heightfield tiles, companion fluids, and micro-clutter instances.
    compileCdlodHeightfieldTile(boundsKey, lodContext, explorer, relief, planetRadiusMeters, compiled);
    compiled.valid = true;
    return compiled;
}

} // namespace derivean::render::terrainTileManager
