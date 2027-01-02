#pragma once

#include <cstdint>
#include <vector>

namespace derivean::terrain::spatialLayout {

// Contiguous 8x8 tiled 2D grid with intra-tile Morton Z-order supporting arbitrary dimensions and aligned row-band
// parallel writes with zero cross-thread false sharing.
template <typename ElementType> struct TiledGrid2D {
    std::uint32_t dimensionX = 0U;
    std::uint32_t dimensionY = 0U;
    std::uint32_t tileStrideX = 0U;
    std::uint32_t tileCountY = 0U;
    std::vector<ElementType> cells;
};

} // namespace derivean::terrain::spatialLayout
