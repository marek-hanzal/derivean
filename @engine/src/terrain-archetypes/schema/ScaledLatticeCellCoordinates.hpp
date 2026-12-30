#pragma once

#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Scaled 3D lattice cell integer coordinates and local fractional offsets in [0, 1).
struct ScaledLatticeCellCoordinates {
    std::int64_t baseCellX = 0;
    std::int64_t baseCellY = 0;
    std::int64_t baseCellZ = 0;
    double fractionX = 0.0;
    double fractionY = 0.0;
    double fractionZ = 0.0;
};

} // namespace derivean::engine::terrainArchetypes::detail
