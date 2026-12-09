#pragma once

#include <cstdint>
#include <optional>

namespace derivean::engine::surfaceExplorer {

struct SurfaceVoxelColumn {
    // Compressed occupancy of identical horizontal cells. The phase model retains the exact volume.
    std::int32_t topLayer;
    double volumeChangeCubicMetersPerSquareMeter;
    // The solid interval is [solidBaseLayer, topLayer). Where present, the substrate touches its base.
    std::optional<std::int32_t> solidBaseLayer{};
};

} // namespace derivean::engine::surfaceExplorer
