#pragma once

#include <cstdint>

namespace derivean::render::terrainTileManager {

// Single-owner surface representation per quadtree tile footprint inside Band A + Band B.
enum class TerrainTileRepresentationKind : std::uint8_t {
    VolumetricDualContouring = 0U,
    SurfaceMeshlet = 1U,
};

} // namespace derivean::render::terrainTileManager
