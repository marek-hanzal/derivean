#pragma once

#include <cstdint>

namespace derivean::render::terrainTileManager {

// Representation kind per quadtree leaf (64x64 curved CDLOD heightfield; Band A 3D overhangs are raymarched on GPU).
enum class TerrainTileRepresentationKind : std::uint8_t {
    CdlodHeightfield = 0U,
};

} // namespace derivean::render::terrainTileManager
