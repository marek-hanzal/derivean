#pragma once
#include "voxel-material/schema/VoxelMaterialTexture.hpp"
#include <array>
#include <cstdint>

namespace derivean::render {
// One instance expands to the three vertices of a single true S01 interface.
struct FlightTriangle {
    std::array<std::array<float, 3>, 3> cornersMeters;
    std::array<float, 3> outward;
    VoxelMaterialTexture material;
    std::uint32_t sourcePoint;
};

static_assert(sizeof(FlightTriangle) == 84);
} // namespace derivean::render
