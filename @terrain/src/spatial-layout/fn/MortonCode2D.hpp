#pragma once

#include "spatial-layout/constant/MortonLookupTables.hpp"
#include "spatial-layout/constant/SpatialLayoutConstants.hpp"
#include "spatial-layout/schema/SpatialCoordinates2D.hpp"

#include <cstdint>

namespace derivean::terrain::spatialLayout {

[[nodiscard]] constexpr std::uint32_t encodeMorton2DNibble(std::uint32_t coordinateX,
                                                           std::uint32_t coordinateY) noexcept {
    return static_cast<std::uint32_t>(morton2DDilatedNibbleTable[coordinateX & 15U]) |
           (static_cast<std::uint32_t>(morton2DDilatedNibbleTable[coordinateY & 15U]) << 1U);
}

// Fast .rodata byte-table 2D Morton dilation and compaction for 8-bit and 16-bit grid coordinates.
[[nodiscard]] constexpr std::uint32_t dilateBits2DLookup(std::uint32_t coordinate) noexcept {
    const std::uint32_t lowByte = static_cast<std::uint32_t>(morton2DDilatedByteTable[coordinate & 0xFFU]);
    const std::uint32_t highByte = static_cast<std::uint32_t>(morton2DDilatedByteTable[(coordinate >> 8U) & 0xFFU]);
    return lowByte | (highByte << 16U);
}

[[nodiscard]] constexpr std::uint32_t compactBits2DLookup(std::uint32_t dilatedBits) noexcept {
    return static_cast<std::uint32_t>(morton2DCompactedByteTable[dilatedBits & 0xFFU]) |
           (static_cast<std::uint32_t>(morton2DCompactedByteTable[(dilatedBits >> 8U) & 0xFFU]) << 4U) |
           (static_cast<std::uint32_t>(morton2DCompactedByteTable[(dilatedBits >> 16U) & 0xFFU]) << 8U) |
           (static_cast<std::uint32_t>(morton2DCompactedByteTable[(dilatedBits >> 24U) & 0xFFU]) << 12U);
}

[[nodiscard]] constexpr std::uint32_t encodeMorton2DByteLookup(std::uint32_t coordinateX,
                                                               std::uint32_t coordinateY) noexcept {
    return static_cast<std::uint32_t>(morton2DDilatedByteTable[coordinateX & 0xFFU]) |
           (static_cast<std::uint32_t>(morton2DDilatedByteTable[coordinateY & 0xFFU]) << 1U);
}

[[nodiscard]] constexpr SpatialCoordinates2D decodeMorton2DLookup(std::uint32_t mortonCode) noexcept {
    return SpatialCoordinates2D{
        .coordinateX = compactBits2DLookup(mortonCode),
        .coordinateY = compactBits2DLookup(mortonCode >> 1U),
    };
}

// Branchless 16-bit -> 32-bit bit dilation placing bits k into positions 2k (Morton 1966; Raman & Wise 2008).
[[nodiscard]] constexpr std::uint32_t dilateBits2D(std::uint32_t coordinate) noexcept {
    std::uint32_t value = coordinate & morton2DMaximumCoordinate;
    value = (value | (value << 8U)) & 0x00FF00FFU;
    value = (value | (value << 4U)) & 0x0F0F0F0FU;
    value = (value | (value << 2U)) & 0x33333333U;
    value = (value | (value << 1U)) & morton2DCoordinateXMask;
    return value;
}

// Branchless 32-bit -> 16-bit bit compaction extracting even bit positions 2k back to bit k.
[[nodiscard]] constexpr std::uint32_t compactBits2D(std::uint32_t dilatedBits) noexcept {
    std::uint32_t value = dilatedBits & morton2DCoordinateXMask;
    value = (value | (value >> 1U)) & 0x33333333U;
    value = (value | (value >> 2U)) & 0x0F0F0F0FU;
    value = (value | (value >> 4U)) & 0x00FF00FFU;
    value = (value | (value >> 8U)) & morton2DMaximumCoordinate;
    return value;
}

[[nodiscard]] constexpr std::uint32_t encodeMorton2DShiftedY(std::uint32_t coordinateY) noexcept {
    return dilateBits2D(coordinateY) << 1U;
}

[[nodiscard]] constexpr std::uint32_t encodeMorton2D(std::uint32_t coordinateX, std::uint32_t coordinateY) noexcept {
    return dilateBits2D(coordinateX) | encodeMorton2DShiftedY(coordinateY);
}

[[nodiscard]] constexpr SpatialCoordinates2D decodeMorton2D(std::uint32_t mortonCode) noexcept {
    return SpatialCoordinates2D{
        .coordinateX = compactBits2D(mortonCode),
        .coordinateY = compactBits2D(mortonCode >> 1U),
    };
}

// O(1) branchless dilated-integer axis stepping (Schrack 1992; Raman & Wise 2008).
[[nodiscard]] constexpr std::uint32_t incrementDilatedAxis2D(std::uint32_t dilatedCoordinate,
                                                             std::uint32_t axisMask) noexcept {
    return ((dilatedCoordinate | (~axisMask)) + 1U) & axisMask;
}

[[nodiscard]] constexpr std::uint32_t decrementDilatedAxis2D(std::uint32_t dilatedCoordinate,
                                                             std::uint32_t axisMask) noexcept {
    return ((dilatedCoordinate & axisMask) - 1U) & axisMask;
}

[[nodiscard]] constexpr std::uint32_t incrementMorton2DX(std::uint32_t mortonCode) noexcept {
    const std::uint32_t nextX = ((mortonCode | morton2DCoordinateYMask) + 1U) & morton2DCoordinateXMask;
    return nextX | (mortonCode & morton2DCoordinateYMask);
}

[[nodiscard]] constexpr std::uint32_t decrementMorton2DX(std::uint32_t mortonCode) noexcept {
    const std::uint32_t previousX = ((mortonCode & morton2DCoordinateXMask) - 1U) & morton2DCoordinateXMask;
    return previousX | (mortonCode & morton2DCoordinateYMask);
}

[[nodiscard]] constexpr std::uint32_t incrementMorton2DY(std::uint32_t mortonCode) noexcept {
    const std::uint32_t nextY = ((mortonCode | morton2DCoordinateXMask) + 1U) & morton2DCoordinateYMask;
    return nextY | (mortonCode & morton2DCoordinateXMask);
}

[[nodiscard]] constexpr std::uint32_t decrementMorton2DY(std::uint32_t mortonCode) noexcept {
    const std::uint32_t previousY = ((mortonCode & morton2DCoordinateYMask) - 1U) & morton2DCoordinateYMask;
    return previousY | (mortonCode & morton2DCoordinateXMask);
}

// Toroidal power-of-two square neighbor stepping where squareMortonMask == (sideDimension * sideDimension) - 1U.
[[nodiscard]] constexpr std::uint32_t incrementMorton2DXWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t squareMortonMask) noexcept {
    return incrementMorton2DX(mortonCode) & squareMortonMask;
}

[[nodiscard]] constexpr std::uint32_t decrementMorton2DXWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t squareMortonMask) noexcept {
    return decrementMorton2DX(mortonCode) & squareMortonMask;
}

[[nodiscard]] constexpr std::uint32_t incrementMorton2DYWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t squareMortonMask) noexcept {
    return incrementMorton2DY(mortonCode) & squareMortonMask;
}

[[nodiscard]] constexpr std::uint32_t decrementMorton2DYWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t squareMortonMask) noexcept {
    return decrementMorton2DY(mortonCode) & squareMortonMask;
}

[[nodiscard]] constexpr std::uint32_t addMorton2DX(std::uint32_t mortonCode, std::uint32_t dilatedDeltaX) noexcept {
    const std::uint32_t sumX =
        ((mortonCode | morton2DCoordinateYMask) + (dilatedDeltaX & morton2DCoordinateXMask)) & morton2DCoordinateXMask;
    return sumX | (mortonCode & morton2DCoordinateYMask);
}

[[nodiscard]] constexpr std::uint32_t addMorton2DY(std::uint32_t mortonCode, std::uint32_t dilatedDeltaY) noexcept {
    const std::uint32_t sumY =
        ((mortonCode | morton2DCoordinateXMask) + (dilatedDeltaY & morton2DCoordinateYMask)) & morton2DCoordinateYMask;
    return sumY | (mortonCode & morton2DCoordinateXMask);
}

} // namespace derivean::terrain::spatialLayout
