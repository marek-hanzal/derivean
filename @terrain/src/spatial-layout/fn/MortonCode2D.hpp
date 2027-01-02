#pragma once

#include "spatial-layout/constant/SpatialLayoutConstants.hpp"
#include "spatial-layout/schema/SpatialCoordinates2D.hpp"

#include <array>
#include <cstdint>

namespace derivean::terrain::spatialLayout {

// Compact 16-entry lookup table for 4-bit Morton dilation (covers 0..15 tile coordinates in 128x128 & 64x64 rings).
inline constexpr std::array<std::uint8_t, 16U> morton2DDilatedNibbleTable{
    0U, 1U, 4U, 5U, 16U, 17U, 20U, 21U, 64U, 65U, 68U, 69U, 80U, 81U, 84U, 85U,
};

[[nodiscard]] constexpr std::uint32_t encodeMorton2DNibble(std::uint32_t coordinateX,
                                                           std::uint32_t coordinateY) noexcept {
    return static_cast<std::uint32_t>(morton2DDilatedNibbleTable[coordinateX & 15U]) |
           (static_cast<std::uint32_t>(morton2DDilatedNibbleTable[coordinateY & 15U]) << 1U);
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
