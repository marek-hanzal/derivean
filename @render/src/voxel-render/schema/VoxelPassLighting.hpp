#pragma once
#include <array>

namespace derivean::render {
struct alignas(16) VoxelPassLighting {
    std::array<float, 4> directionAndIrradiance{};
    std::array<float, 4> exposureAndTextureSize{};
    std::array<float, 4> towardCamera{};
};

static_assert(sizeof(VoxelPassLighting) == 48);
} // namespace derivean::render
