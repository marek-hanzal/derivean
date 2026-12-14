#pragma once
#include <array>

namespace derivean::render {
// One opaque 2-by-1 material texture. Both texels are fetched without spatial filtering.
struct VoxelMaterialTexture {
    // Linear display reflectance in the first three channels, roughness in the fourth.
    std::array<float, 4> reflectanceAndRoughness;
    // Signed linear S04 radiance in W/(m² sr), then dimensionless gloss.
    std::array<float, 4> emissionAndGloss;

    bool operator==(const VoxelMaterialTexture&) const = default;
};
} // namespace derivean::render
