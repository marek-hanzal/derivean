#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::terrainTileManager {

// Compact 48-byte (3 x float4) GPU vertex for unified 64x64 (65x65 vertex) CDLOD geomorphing terrain tiles:
// - positionAndCoarseElevation: .xz = chart (east, south) meters, .y = fine elevation, .w = coarse LOD L+1 elevation.
// - fineAndCoarseOctahedralNormals: .xy = fine Cigolle et al. (2014) octahedral normal, .zw = coarse LOD L+1 normal.
// - packedMatterThermalAndAlbedo: .x = packed 13-class matter + AO word, .y = temperature/optics/molten flag,
//   .z = linear matte albedo + snow, .w = warped 3D stratigraphicHeightOffsetMeters (0.0 for legacy archetypes).
struct alignas(16) CdlodTerrainGpuVertex {
    glm::vec4 positionAndCoarseElevation{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 fineAndCoarseOctahedralNormals{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 packedMatterThermalAndAlbedo{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(CdlodTerrainGpuVertex) == 48U);

} // namespace derivean::render::terrainTileManager
