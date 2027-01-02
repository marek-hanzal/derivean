#pragma once

#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "spatial-layout/constant/MortonLookupTables.hpp"
#include "spatial-layout/constant/SpatialLayoutConstants.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/MortonCode3D.hpp"
#include "spatial-layout/schema/CompactMorton3DLayoutDescriptor.hpp"
#include "spatial-layout/schema/SpatialCoordinates3D.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>

namespace derivean::terrain::spatialLayout {

// Builds a dense zero-gap compact 3D Morton layout descriptor for arbitrary power-of-two 3D extents (e.g., 32x32x32
// cubic or 64x32x64 non-cubic toroidal brick pools).
[[nodiscard]] constexpr CompactMorton3DLayoutDescriptor makeCompactMorton3DLayoutDescriptor(
    std::uint32_t dimensionX, std::uint32_t dimensionY, std::uint32_t dimensionZ) noexcept {
    CompactMorton3DLayoutDescriptor descriptor{};
    if (!std::has_single_bit(dimensionX) || !std::has_single_bit(dimensionY) || !std::has_single_bit(dimensionZ)) {
        return descriptor;
    }
    const std::uint32_t bitsX = static_cast<std::uint32_t>(std::countr_zero(dimensionX));
    const std::uint32_t bitsY = static_cast<std::uint32_t>(std::countr_zero(dimensionY));
    const std::uint32_t bitsZ = static_cast<std::uint32_t>(std::countr_zero(dimensionZ));
    const std::uint32_t totalBits = bitsX + bitsY + bitsZ;
    const std::uint32_t commonCubeBits = std::min({bitsX, bitsY, bitsZ});
    if (totalBits > 31U || commonCubeBits > morton3DCoordinateBitCount) {
        return descriptor;
    }

    const std::uint32_t remainingBitsX = bitsX - commonCubeBits;
    const std::uint32_t remainingBitsY = bitsY - commonCubeBits;
    const std::uint32_t remainingBitsZ = bitsZ - commonCubeBits;

    CompactMorton3DResidualAxisKind residualKind = CompactMorton3DResidualAxisKind::Cubic;
    std::uint32_t secondaryPlaneBits = 0U;
    std::uint32_t trailingAxisIdentifier = 0U;
    if (remainingBitsX != 0U || remainingBitsY != 0U || remainingBitsZ != 0U) {
        if (remainingBitsY == 0U) {
            residualKind = CompactMorton3DResidualAxisKind::PlaneXZ;
            secondaryPlaneBits = std::min(remainingBitsX, remainingBitsZ);
            trailingAxisIdentifier = (remainingBitsX > secondaryPlaneBits) ? 0U : 2U;
        } else if (remainingBitsZ == 0U) {
            residualKind = CompactMorton3DResidualAxisKind::PlaneXY;
            secondaryPlaneBits = std::min(remainingBitsX, remainingBitsY);
            trailingAxisIdentifier = (remainingBitsX > secondaryPlaneBits) ? 0U : 1U;
        } else {
            residualKind = CompactMorton3DResidualAxisKind::PlaneYZ;
            secondaryPlaneBits = std::min(remainingBitsY, remainingBitsZ);
            trailingAxisIdentifier = (remainingBitsY > secondaryPlaneBits) ? 1U : 2U;
        }
    }
    if (secondaryPlaneBits > morton2DCoordinateBitCount) {
        return descriptor;
    }

    const std::uint32_t commonCodeBits = 3U * commonCubeBits;
    const std::uint32_t planeCodeBits = 2U * secondaryPlaneBits;
    descriptor.dimensionX = dimensionX;
    descriptor.dimensionY = dimensionY;
    descriptor.dimensionZ = dimensionZ;
    descriptor.totalCellCount = 1U << totalBits;
    descriptor.commonCubeCoordinateMask = (1U << commonCubeBits) - 1U;
    descriptor.commonCubeCodeMask = (1U << commonCodeBits) - 1U;
    descriptor.secondaryPlaneCoordinateMask = (1U << secondaryPlaneBits) - 1U;
    descriptor.secondaryPlaneCodeMask = (1U << planeCodeBits) - 1U;
    descriptor.bitsX = static_cast<std::uint8_t>(bitsX);
    descriptor.bitsY = static_cast<std::uint8_t>(bitsY);
    descriptor.bitsZ = static_cast<std::uint8_t>(bitsZ);
    descriptor.commonCubeBits = static_cast<std::uint8_t>(commonCubeBits);
    descriptor.commonCubeCodeBitCount = static_cast<std::uint8_t>(commonCodeBits);
    descriptor.secondaryPlaneBits = static_cast<std::uint8_t>(secondaryPlaneBits);
    descriptor.secondaryPlaneCodeBitCount = static_cast<std::uint8_t>(planeCodeBits);
    descriptor.trailingAxisIdentifier = static_cast<std::uint8_t>(trailingAxisIdentifier);
    descriptor.residualAxisKind = residualKind;
    descriptor.valid = true;
    return descriptor;
}

[[nodiscard]] constexpr std::uint32_t encodeCompactMorton3D(const CompactMorton3DLayoutDescriptor& descriptor,
                                                            std::uint32_t coordinateX, std::uint32_t coordinateY,
                                                            std::uint32_t coordinateZ) noexcept {
    const std::uint32_t lowCode = encodeMorton3D(coordinateX & descriptor.commonCubeCoordinateMask,
                                                 coordinateY & descriptor.commonCubeCoordinateMask,
                                                 coordinateZ & descriptor.commonCubeCoordinateMask);
    if (descriptor.residualAxisKind == CompactMorton3DResidualAxisKind::Cubic) {
        return lowCode;
    }
    const std::uint32_t highX = coordinateX >> descriptor.commonCubeBits;
    const std::uint32_t highY = coordinateY >> descriptor.commonCubeBits;
    const std::uint32_t highZ = coordinateZ >> descriptor.commonCubeBits;
    std::uint32_t firstAxis = 0U;
    std::uint32_t secondAxis = 0U;
    switch (descriptor.residualAxisKind) {
    case CompactMorton3DResidualAxisKind::Cubic:
        return lowCode;
    case CompactMorton3DResidualAxisKind::PlaneXZ:
        firstAxis = highX;
        secondAxis = highZ;
        break;
    case CompactMorton3DResidualAxisKind::PlaneXY:
        firstAxis = highX;
        secondAxis = highY;
        break;
    case CompactMorton3DResidualAxisKind::PlaneYZ:
        firstAxis = highY;
        secondAxis = highZ;
        break;
    default:
        engine::branchlessMath::markUnreachable();
    }
    const std::uint32_t planeCode = encodeMorton2D(firstAxis & descriptor.secondaryPlaneCoordinateMask,
                                                   secondAxis & descriptor.secondaryPlaneCoordinateMask);
    const std::uint32_t trailingBits =
        (firstAxis >> descriptor.secondaryPlaneBits) | (secondAxis >> descriptor.secondaryPlaneBits);
    const std::uint32_t trailingShift =
        static_cast<std::uint32_t>(descriptor.commonCubeCodeBitCount) + descriptor.secondaryPlaneCodeBitCount;
    return lowCode | (planeCode << descriptor.commonCubeCodeBitCount) | (trailingBits << trailingShift);
}

[[nodiscard]] constexpr SpatialCoordinates3D decodeCompactMorton3D(const CompactMorton3DLayoutDescriptor& descriptor,
                                                                   std::uint32_t compactMortonIndex) noexcept {
    SpatialCoordinates3D coordinates = decodeMorton3D(compactMortonIndex & descriptor.commonCubeCodeMask);
    if (descriptor.residualAxisKind == CompactMorton3DResidualAxisKind::Cubic) {
        return coordinates;
    }
    const std::uint32_t residualCode = compactMortonIndex >> descriptor.commonCubeCodeBitCount;
    const SpatialCoordinates2D planeCoordinates = decodeMorton2D(residualCode & descriptor.secondaryPlaneCodeMask);
    const std::uint32_t firstPlaneBits = planeCoordinates.coordinateX << descriptor.commonCubeBits;
    const std::uint32_t secondPlaneBits = planeCoordinates.coordinateY << descriptor.commonCubeBits;
    switch (descriptor.residualAxisKind) {
    case CompactMorton3DResidualAxisKind::Cubic:
        return coordinates;
    case CompactMorton3DResidualAxisKind::PlaneXZ:
        coordinates.coordinateX |= firstPlaneBits;
        coordinates.coordinateZ |= secondPlaneBits;
        break;
    case CompactMorton3DResidualAxisKind::PlaneXY:
        coordinates.coordinateX |= firstPlaneBits;
        coordinates.coordinateY |= secondPlaneBits;
        break;
    case CompactMorton3DResidualAxisKind::PlaneYZ:
        coordinates.coordinateY |= firstPlaneBits;
        coordinates.coordinateZ |= secondPlaneBits;
        break;
    default:
        engine::branchlessMath::markUnreachable();
    }
    const std::uint32_t trailingValue = residualCode >> descriptor.secondaryPlaneCodeBitCount;
    if (trailingValue != 0U) {
        const std::uint32_t trailingCoordinateShift =
            static_cast<std::uint32_t>(descriptor.commonCubeBits) + descriptor.secondaryPlaneBits;
        const std::uint32_t shiftedTrailing = trailingValue << trailingCoordinateShift;
        if (descriptor.trailingAxisIdentifier == 0U) {
            coordinates.coordinateX |= shiftedTrailing;
        } else if (descriptor.trailingAxisIdentifier == 1U) {
            coordinates.coordinateY |= shiftedTrailing;
        } else {
            coordinates.coordinateZ |= shiftedTrailing;
        }
    }
    return coordinates;
}

// Hybrid 4x4x4 Vertical-First Morton-Tiled 3D layout: compact 3D Morton Z-order across 4x4x4 micro-bricks paired with
// stride-1 vertical (Y-innermost) intra-brick indexing ((localZ << 4) | (localX << 2) | localY) for cache-line-packed
// vertical column sweeps and branchless zero-division coordinate decoding.
[[nodiscard]] constexpr std::uint32_t encodeMortonTiled4x4x4VerticalFirst3D(
    const CompactMorton3DLayoutDescriptor& microBrickLayout, std::uint32_t coordinateX, std::uint32_t coordinateY,
    std::uint32_t coordinateZ) noexcept {
    const std::uint32_t brickCode =
        encodeCompactMorton3D(microBrickLayout, coordinateX >> mortonBrick4DimensionShift,
                              coordinateY >> mortonBrick4DimensionShift, coordinateZ >> mortonBrick4DimensionShift);
    const std::uint32_t intraBrickOffset = ((coordinateZ & mortonBrick4CoordinateMask) << 4U) |
                                           ((coordinateX & mortonBrick4CoordinateMask) << 2U) |
                                           (coordinateY & mortonBrick4CoordinateMask);
    return (brickCode << mortonBrick4CellsPerBrickShift) | intraBrickOffset;
}

[[nodiscard]] constexpr SpatialCoordinates3D decodeMortonTiled4x4x4VerticalFirst3D(
    const CompactMorton3DLayoutDescriptor& microBrickLayout, std::uint32_t mortonTiledIndex) noexcept {
    const SpatialCoordinates3D brickCoordinates =
        decodeCompactMorton3D(microBrickLayout, mortonTiledIndex >> mortonBrick4CellsPerBrickShift);
    return SpatialCoordinates3D{
        .coordinateX = (brickCoordinates.coordinateX << mortonBrick4DimensionShift) |
                       ((mortonTiledIndex >> 2U) & mortonBrick4CoordinateMask),
        .coordinateY = (brickCoordinates.coordinateY << mortonBrick4DimensionShift) |
                       (mortonTiledIndex & mortonBrick4CoordinateMask),
        .coordinateZ = (brickCoordinates.coordinateZ << mortonBrick4DimensionShift) |
                       ((mortonTiledIndex >> 4U) & mortonBrick4CoordinateMask),
    };
}

} // namespace derivean::terrain::spatialLayout
