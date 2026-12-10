#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

struct SurfaceVoxelColumn {
    // Quantized surface height in vertical voxel layers (surfaceVoxelHeightMeters = 1/8 m per layer).
    std::int32_t topLayer = 0;
};

} // namespace derivean::engine::surfaceExplorer
