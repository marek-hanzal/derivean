#pragma once

#include <cstdint>

namespace derivean::render::terrainTileManager {

// Per-draw vertex uniform block for CdlodTerrain.vert.slang supplying vertex arena base offset and continuous
// Strugar (2009) CDLOD geomorphing range anchored strictly to observer chart position and altitude.
struct alignas(16) CdlodTerrainBatchUniforms {
    std::uint32_t baseVertexOffset = 0U;
    float morphStartDistanceMeters = 0.0f;
    float morphEndDistanceMeters = 1.0f;
    float observerAltitudeMeters = 0.0f;
    float observerChartEastMeters = 0.0f;
    float observerChartSouthMeters = 0.0f;
    float reservedZero = 0.0f;
    float reservedOne = 0.0f;
};

static_assert(sizeof(CdlodTerrainBatchUniforms) == 32U);

} // namespace derivean::render::terrainTileManager
