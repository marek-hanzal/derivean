#pragma once
#include "voxel-material/schema/VoxelMaterialSource.hpp"

namespace derivean::render {
struct AppearanceExposure {
    VoxelMaterialSource source;
    double areaSquareMeters;
    double largestPointAreaSquareMeters;
};
} // namespace derivean::render
