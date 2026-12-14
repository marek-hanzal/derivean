#pragma once
#include <cstdint>

namespace derivean::engine::voxelGrid {
struct ExposedContribution {
    std::uint32_t point;
    double areaSquareMeters;
};
} // namespace derivean::engine::voxelGrid
