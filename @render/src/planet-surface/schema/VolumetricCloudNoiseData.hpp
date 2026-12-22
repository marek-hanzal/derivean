#pragma once

#include <cstdint>
#include <vector>

namespace derivean::render::world {

// Process-cached mipmapped tileable 3D Perlin-Worley cloud shape (64^3 RGBA8, 7 mips) and fine cauliflower detail
// (64^3 RGBA8, 7 mips) volumes for L2-cache-friendly hardware trilinear LOD filtering from overhead cumulus to 460 km.
struct VolumetricCloudNoiseData {
    std::uint32_t shapeDimensionTexels = 64U;
    std::uint32_t detailDimensionTexels = 64U;
    std::vector<std::vector<std::uint8_t>> shapeMipLevels;
    std::vector<std::vector<std::uint8_t>> detailMipLevels;
};

} // namespace derivean::render::world
