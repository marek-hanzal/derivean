#pragma once
#include "voxel-material/schema/VoxelMaterialTexture.hpp"
#include <array>

namespace derivean::render {
// One instance expands to the three vertices of a single true S01 interface.
struct FlightTriangle {
    std::array<std::array<float, 3>, 3> cornersMeters;
    std::array<float, 3> outward;
    VoxelMaterialTexture material;
};

static_assert(sizeof(FlightTriangle) == 80);
} // namespace derivean::render
