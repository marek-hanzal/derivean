#pragma once

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::world {

// Process-cached mipmapped tileable 512x512 x 7-layer geological micro-detail RGBA8 texture arrays.
// Each vector holds layerCount * mipLevelCount slices indexed by layerIndex * mipLevelCount + mipLevel.
struct SurfaceDetailTextureData {
    std::uint32_t widthTexels = surfaceDetailTextureWidthTexels;
    std::uint32_t heightTexels = surfaceDetailTextureHeightTexels;
    std::uint32_t layerCount = surfaceDetailTextureLayerCount;
    std::uint32_t mipLevelCount = surfaceDetailTextureMipLevelCount;
    std::vector<std::vector<std::uint8_t>> normalHeightCavityLayerMipBytes;
    std::vector<std::vector<std::uint8_t>> materialDetailLayerMipBytes;
};

} // namespace derivean::render::world
