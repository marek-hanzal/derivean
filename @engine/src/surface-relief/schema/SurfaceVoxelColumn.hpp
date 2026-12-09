#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

struct SurfaceVoxelColumn {
    // Compressed occupancy of identical horizontal cells. The phase model retains the exact volume.
    std::int32_t topLayer;
    double volumeChangeCubicMetersPerSquareMeter;
};

} // namespace derivean::engine::surfaceExplorer
