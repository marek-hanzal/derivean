#pragma once

#include "spatial-layout/schema/CompactMorton3DLayoutDescriptor.hpp"

#include <vector>

namespace derivean::terrain::spatialLayout {

// Contiguous power-of-two 3D grid stored in compact 3D Morton (Z-order) layout with dense zero-gap indexing across
// cubic and non-cubic power-of-two extents.
template <typename ElementType> struct MortonGrid3D {
    CompactMorton3DLayoutDescriptor layout{};
    std::vector<ElementType> cells;
};

} // namespace derivean::terrain::spatialLayout
