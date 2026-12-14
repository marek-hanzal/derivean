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
    std::uint32_t exposureCount;
};
} // namespace derivean::engine::terrainDetail
