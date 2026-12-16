#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

struct SurfaceVoxelColumn {
    // Quantized surface height in vertical voxel layers (surfaceVoxelHeightMeters = 1 / surfaceCellsPerMeter per
    // layer).
    std::int32_t topLayer = 0;
    std::int32_t floorLayer = 0;
    std::int32_t ceilingLayer = 0;

    bool operator==(const SurfaceVoxelColumn&) const = default;
};

} // namespace derivean::engine::surfaceExplorer
