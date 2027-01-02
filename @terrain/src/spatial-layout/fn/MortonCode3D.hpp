#pragma once

#include "spatial-layout/constant/MortonLookupTables.hpp"
#include "spatial-layout/constant/SpatialLayoutConstants.hpp"
#include "spatial-layout/schema/SpatialCoordinates3D.hpp"

#include <cstdint>

namespace derivean::terrain::spatialLayout {

// Fast .rodata byte-table 3D Morton dilation for 8-bit coordinates [0..255] and 10-bit coordinates [0..1023].
[[nodiscard]] constexpr std::uint32_t dilateBits3DLookup(std::uint32_t coordinate) noexcept {
    const std::uint32_t lowBits = morton3DDilatedByteTable[coordinate & 0xFFU];
    const std::uint32_t highBits = morton3DDilatedByteTable[(coordinate >> 8U) & 0x03U] << 24U;
    return lowBits | highBits;
}

[[nodiscard]] constexpr std::uint32_t encodeMorton3DByteLookup(std::uint32_t coordinateX, std::uint32_t coordinateY,
                                                               std::uint32_t coordinateZ) noexcept {
    return morton3DDilatedByteTable[coordinateX & 0xFFU] | (morton3DDilatedByteTable[coordinateY & 0xFFU] << 1U) |
           (morton3DDilatedByteTable[coordinateZ & 0xFFU] << 2U);
}

// Branchless 10-bit -> 30-bit bit dilation placing bits k into positions 3k (Morton 1966; Raman & Wise 2008).
[[nodiscard]] constexpr std::uint32_t dilateBits3D(std::uint32_t coordinate) noexcept {
    std::uint32_t value = coordinate & morton3DMaximumCoordinate;
    value = (value | (value << 16U)) & 0x030000FFU;
    value = (value | (value << 8U)) & 0x0300F00FU;
    value = (value | (value << 4U)) & 0x030C30C3U;
    value = (value | (value << 2U)) & morton3DCoordinateXMask;
    return value;
}

// Branchless 30-bit -> 10-bit bit compaction extracting bit positions 3k back to bit k.
[[nodiscard]] constexpr std::uint32_t compactBits3D(std::uint32_t dilatedBits) noexcept {
    std::uint32_t value = dilatedBits & morton3DCoordinateXMask;
    value = (value | (value >> 2U)) & 0x030C30C3U;
    value = (value | (value >> 4U)) & 0x0300F00FU;
    value = (value | (value >> 8U)) & 0x030000FFU;
    value = (value | (value >> 16U)) & morton3DMaximumCoordinate;
    return value;
}

[[nodiscard]] constexpr std::uint32_t encodeMorton3D(std::uint32_t coordinateX, std::uint32_t coordinateY,
                                                     std::uint32_t coordinateZ) noexcept {
    return dilateBits3D(coordinateX) | (dilateBits3D(coordinateY) << 1U) | (dilateBits3D(coordinateZ) << 2U);
}

[[nodiscard]] constexpr SpatialCoordinates3D decodeMorton3D(std::uint32_t mortonCode) noexcept {
    return SpatialCoordinates3D{
        .coordinateX = compactBits3D(mortonCode),
        .coordinateY = compactBits3D(mortonCode >> 1U),
        .coordinateZ = compactBits3D(mortonCode >> 2U),
    };
}

// O(1) branchless 3D dilated-integer neighbor stepping (Schrack 1992; Raman & Wise 2008).
[[nodiscard]] constexpr std::uint32_t incrementDilatedAxis3DWrapped(std::uint32_t dilatedCoordinate,
                                                                    std::uint32_t axisMask,
                                                                    std::uint32_t wrappedAxisMask) noexcept {
    return ((dilatedCoordinate | (~axisMask)) + 1U) & wrappedAxisMask;
}

[[nodiscard]] constexpr std::uint32_t decrementDilatedAxis3DWrapped(std::uint32_t dilatedCoordinate,
                                                                    std::uint32_t axisMask,
                                                                    std::uint32_t wrappedAxisMask) noexcept {
    return ((dilatedCoordinate & axisMask) - 1U) & wrappedAxisMask;
}

[[nodiscard]] constexpr std::uint32_t incrementMorton3DAxis(std::uint32_t mortonCode, std::uint32_t axisMask) noexcept {
    const std::uint32_t otherAxesMask = morton3DValidBitsMask & (~axisMask);
    const std::uint32_t nextAxis = ((mortonCode | (~axisMask)) + 1U) & axisMask;
    return nextAxis | (mortonCode & otherAxesMask);
}

[[nodiscard]] constexpr std::uint32_t decrementMorton3DAxis(std::uint32_t mortonCode, std::uint32_t axisMask) noexcept {
    const std::uint32_t otherAxesMask = morton3DValidBitsMask & (~axisMask);
    const std::uint32_t previousAxis = ((mortonCode & axisMask) - 1U) & axisMask;
    return previousAxis | (mortonCode & otherAxesMask);
}

[[nodiscard]] constexpr std::uint32_t incrementMorton3DX(std::uint32_t mortonCode) noexcept {
    return incrementMorton3DAxis(mortonCode, morton3DCoordinateXMask);
}

[[nodiscard]] constexpr std::uint32_t decrementMorton3DX(std::uint32_t mortonCode) noexcept {
    return decrementMorton3DAxis(mortonCode, morton3DCoordinateXMask);
}

[[nodiscard]] constexpr std::uint32_t incrementMorton3DY(std::uint32_t mortonCode) noexcept {
    return incrementMorton3DAxis(mortonCode, morton3DCoordinateYMask);
}

[[nodiscard]] constexpr std::uint32_t decrementMorton3DY(std::uint32_t mortonCode) noexcept {
    return decrementMorton3DAxis(mortonCode, morton3DCoordinateYMask);
}

[[nodiscard]] constexpr std::uint32_t incrementMorton3DZ(std::uint32_t mortonCode) noexcept {
    return incrementMorton3DAxis(mortonCode, morton3DCoordinateZMask);
}

[[nodiscard]] constexpr std::uint32_t decrementMorton3DZ(std::uint32_t mortonCode) noexcept {
    return decrementMorton3DAxis(mortonCode, morton3DCoordinateZMask);
}

[[nodiscard]] constexpr std::uint32_t incrementMorton3DXWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t cubeMortonMask) noexcept {
    return incrementMorton3DX(mortonCode) & cubeMortonMask;
}

[[nodiscard]] constexpr std::uint32_t decrementMorton3DXWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t cubeMortonMask) noexcept {
    return decrementMorton3DX(mortonCode) & cubeMortonMask;
}

[[nodiscard]] constexpr std::uint32_t incrementMorton3DYWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t cubeMortonMask) noexcept {
    return incrementMorton3DY(mortonCode) & cubeMortonMask;
}

[[nodiscard]] constexpr std::uint32_t decrementMorton3DYWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t cubeMortonMask) noexcept {
    return decrementMorton3DY(mortonCode) & cubeMortonMask;
}

[[nodiscard]] constexpr std::uint32_t incrementMorton3DZWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t cubeMortonMask) noexcept {
    return incrementMorton3DZ(mortonCode) & cubeMortonMask;
}

[[nodiscard]] constexpr std::uint32_t decrementMorton3DZWrapped(std::uint32_t mortonCode,
                                                                std::uint32_t cubeMortonMask) noexcept {
    return decrementMorton3DZ(mortonCode) & cubeMortonMask;
}

} // namespace derivean::terrain::spatialLayout
