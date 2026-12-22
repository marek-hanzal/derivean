#pragma once

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Same-face 2D cube-sphere tile-box bounds covering a homogeneous single-triangle regional envelope.
struct RegionalFaceTileBox {
    double boxMinimumScaledU = 0.0;
    double boxMaximumScaledU = 0.0;
    double boxMinimumScaledV = 0.0;
    double boxMaximumScaledV = 0.0;
    std::uint32_t minimumTileX = 0U;
    std::uint32_t maximumTileX = 0U;
    std::uint32_t minimumTileY = 0U;
    std::uint32_t maximumTileY = 0U;
};

} // namespace derivean::simulation::crustalImpacts
