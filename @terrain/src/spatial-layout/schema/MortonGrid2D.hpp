#pragma once

#include <cstdint>
#include <vector>

namespace derivean::terrain::spatialLayout {

// Contiguous power-of-two square 2D grid stored in Morton (Z-order) curve layout for L1/L2 spatial locality.
template <typename ElementType> struct MortonGrid2D {
    std::uint32_t sideDimension = 0U;
    std::uint32_t coordinateMask = 0U;
    std::uint32_t mortonCodeMask = 0U;
    std::vector<ElementType> cells;
};

} // namespace derivean::terrain::spatialLayout
