#pragma once
#include <array>

namespace derivean::render {
// Same five float4s as LightTriangle in TerrainLight.slang. The normal occupies the three spare channels.
struct alignas(16) LightTriangle {
    std::array<float, 4> originAndNormalX;
    std::array<float, 4> firstEdgeAndNormalY;
    std::array<float, 4> secondEdgeAndNormalZ;
    std::array<float, 4> reflectanceAndRoughness;
    std::array<float, 4> emissionAndGloss;
};

static_assert(sizeof(LightTriangle) == 80);
} // namespace derivean::render
