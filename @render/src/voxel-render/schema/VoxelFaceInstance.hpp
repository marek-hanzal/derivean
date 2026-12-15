#pragma once
#include <array>
#include <cstdint>

namespace derivean::render {
// One instance expands to the six vertices of a single exposed side.
struct VoxelFaceInstance {
    std::array<float, 3> lowerCornerMeters{};
    std::uint32_t faceAndMaterial = 0;

    bool operator==(const VoxelFaceInstance&) const = default;
};

static_assert(sizeof(VoxelFaceInstance) == 16);
} // namespace derivean::render
