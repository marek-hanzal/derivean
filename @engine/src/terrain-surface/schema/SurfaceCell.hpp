#pragma once
#include <cstdint>

namespace derivean::engine::terrainDetail {
struct SurfaceCell {
    // Offsets from SurfaceTile::box.lower and the S09b VoxelFace bit mask.
    std::uint8_t offsetX;
    std::uint8_t offsetY;
    std::uint8_t offsetZ;
    std::uint8_t exposedFaces;
    std::uint32_t firstExposure;
    std::uint16_t exposureCount;
    // Zero for an ambiguous owner. Positive values identify the sole point with
    // volume in this cell, independently of the S04 owner chosen for appearance.
    std::uint16_t volumePointPlusOne = 0;
};

static_assert(sizeof(SurfaceCell) == 12);
} // namespace derivean::engine::terrainDetail
