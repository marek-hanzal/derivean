#pragma once

#include "world-terrain-base/schema/TerrainCorner.hpp"

#include <vector>

namespace derivean::world {

// Immutable after grid construction. Cell corners run across the lower row, then the upper row.
struct TerrainStencil {
    std::uint32_t panelWidth{};
    double planetRadiusMeters{};
    std::vector<TerrainCorner> corners;
    std::vector<std::array<std::uint16_t, 4>> cellCorners;
    std::vector<std::array<double, 4>> panelCorrectionWeights;
};

} // namespace derivean::world
