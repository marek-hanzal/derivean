#pragma once
#include "terrain-light/schema/LightTriangle.hpp"
#include <array>
#include <cstddef>

namespace derivean::render {
inline constexpr std::size_t maximumLightTriangles = 32;

struct alignas(16) VoxelPassLighting {
    std::array<float, 4> directionAndIrradiance{};
    std::array<float, 4> exposureAndTextureSize{};
    std::array<float, 4> towardCamera{};
    std::array<LightTriangle, maximumLightTriangles> surfaces{};
};

static_assert(sizeof(VoxelPassLighting) == 48 + maximumLightTriangles * sizeof(LightTriangle));
} // namespace derivean::render
