#pragma once

#include <cstdint>

namespace derivean::render::gpuMeshlets {

struct CachedMeshletRingPlacement {
    double originWestMeters = 0.0;
    double originNorthMeters = 0.0;
    std::uint32_t holeMinimumX = 0U;
    std::uint32_t holeMinimumZ = 0U;
    std::uint32_t holeMaximumX = 0U;
    std::uint32_t holeMaximumZ = 0U;
    bool initialized = false;
};

} // namespace derivean::render::gpuMeshlets
