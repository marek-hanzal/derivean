#pragma once

#include <cstdint>

namespace derivean::render::terrainTileManager {

// Single-owner representation per quadtree leaf: fast 64x64 curved CDLOD heightfield across >95% of tiles from 0 m to
// 524+ km, or near-field 3D Dual Contouring (LOD 0..2, edge <= 64 m) strictly where active 3D overhangs exist.
enum class TerrainTileRepresentationKind : std::uint8_t {
    CdlodHeightfield = 0U,
    VolumetricDualContouring = 1U,
};

} // namespace derivean::render::terrainTileManager
