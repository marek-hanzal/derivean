#pragma once
#include <array>

namespace derivean::render {
// Rows operate on focus-relative planetary XYZ, in metres.
struct alignas(16) VoxelPassCamera {
    std::array<float, 4> focusOffsetAndVoxelEdge{};
    std::array<float, 4> horizontalClip{};
    std::array<float, 4> verticalClip{};
    std::array<float, 4> depthClip{};
};

static_assert(sizeof(VoxelPassCamera) == 64);
} // namespace derivean::render
