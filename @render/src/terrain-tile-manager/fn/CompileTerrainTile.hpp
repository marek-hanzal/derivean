#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileKey.hpp"

namespace derivean::render::terrainTileManager {

// Compiles ONE atomic terrain tile (solid surface + companion FluidChannel mesh) completely independently from its own
// (westMeters, northMeters, edgeMeters, representationKind) and read-only explorer/relief snapshots. Bitwise
// deterministic across single-thread and multi-thread WorkQueue execution (1T == NT) with zero neighbor tile coupling.
[[nodiscard]] CompiledTerrainTile compileTerrainTile(const TerrainTileKey& tileKey,
                                                     const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                     const engine::surfaceExplorer::SurfaceRelief& relief,
                                                     double planetRadiusMeters);

} // namespace derivean::render::terrainTileManager
