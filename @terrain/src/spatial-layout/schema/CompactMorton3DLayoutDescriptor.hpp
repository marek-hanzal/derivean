#pragma once

#include <cstdint>

namespace derivean::terrain::spatialLayout {

enum class CompactMorton3DResidualAxisKind : std::uint8_t {
    Cubic = 0U,
    PlaneXZ = 1U,
    PlaneXY = 2U,
    PlaneYZ = 3U,
};

// Precomputed bit widths and masks for dense power-of-two 3D Morton (Z-order) indexing over arbitrary rectangular
// power-of-two 3D extents (e.g., 32x32x32 cubic and 64x32x64 non-cubic toroidal brick grids) with zero wasted slots.
struct CompactMorton3DLayoutDescriptor {
    std::uint32_t dimensionX = 0U;
    std::uint32_t dimensionY = 0U;
    std::uint32_t dimensionZ = 0U;
    std::uint32_t totalCellCount = 0U;
    std::uint32_t commonCubeCoordinateMask = 0U;
    std::uint32_t commonCubeCodeMask = 0U;
    std::uint32_t secondaryPlaneCoordinateMask = 0U;
    std::uint32_t secondaryPlaneCodeMask = 0U;
    std::uint8_t bitsX = 0U;
    std::uint8_t bitsY = 0U;
    std::uint8_t bitsZ = 0U;
    std::uint8_t commonCubeBits = 0U;
    std::uint8_t commonCubeCodeBitCount = 0U;
    std::uint8_t secondaryPlaneBits = 0U;
    std::uint8_t secondaryPlaneCodeBitCount = 0U;
    std::uint8_t trailingAxisIdentifier = 0U;
    CompactMorton3DResidualAxisKind residualAxisKind = CompactMorton3DResidualAxisKind::Cubic;
    bool valid = false;
};

} // namespace derivean::terrain::spatialLayout
