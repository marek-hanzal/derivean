// Pure C++23 consteval Morton (Z-order) 2D & 3D bit-dilation and compaction lookup tables placed strictly in .rodata
// (zero startup time, zero heap allocations; Morton 1966; Raman & Wise 2008; docs/credits.md).
#pragma once

#include "spatial-layout/constant/SpatialLayoutConstants.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::terrain::spatialLayout {

namespace detail {

[[nodiscard]] consteval std::uint32_t dilateCoordinateBits2DReference(std::uint32_t coordinate,
                                                                      std::uint32_t bitCount) noexcept {
    std::uint32_t dilated = 0U;
    for (std::uint32_t bitIndex = 0U; bitIndex < bitCount; ++bitIndex) {
        dilated |= ((coordinate >> bitIndex) & 1U) << (2U * bitIndex);
    }
    return dilated;
}

[[nodiscard]] consteval std::uint32_t compactCoordinateBits2DReference(std::uint32_t interleavedBits,
                                                                       std::uint32_t outputBitCount) noexcept {
    std::uint32_t compacted = 0U;
    for (std::uint32_t bitIndex = 0U; bitIndex < outputBitCount; ++bitIndex) {
        compacted |= ((interleavedBits >> (2U * bitIndex)) & 1U) << bitIndex;
    }
    return compacted;
}

[[nodiscard]] consteval std::uint32_t dilateCoordinateBits3DReference(std::uint32_t coordinate,
                                                                      std::uint32_t bitCount) noexcept {
    std::uint32_t dilated = 0U;
    for (std::uint32_t bitIndex = 0U; bitIndex < bitCount; ++bitIndex) {
        dilated |= ((coordinate >> bitIndex) & 1U) << (3U * bitIndex);
    }
    return dilated;
}

[[nodiscard]] consteval std::array<std::uint8_t, 16U> generateMorton2DDilatedNibbleTable() noexcept {
    std::array<std::uint8_t, 16U> table{};
    for (std::uint32_t nibble = 0U; nibble < 16U; ++nibble) {
        table[nibble] = static_cast<std::uint8_t>(dilateCoordinateBits2DReference(nibble, 4U));
    }
    return table;
}

[[nodiscard]] consteval std::array<std::uint16_t, 256U> generateMorton2DDilatedByteTable() noexcept {
    std::array<std::uint16_t, 256U> table{};
    for (std::uint32_t byteValue = 0U; byteValue < 256U; ++byteValue) {
        table[byteValue] = static_cast<std::uint16_t>(dilateCoordinateBits2DReference(byteValue, 8U));
    }
    return table;
}

[[nodiscard]] consteval std::array<std::uint8_t, 256U> generateMorton2DCompactedByteTable() noexcept {
    std::array<std::uint8_t, 256U> table{};
    for (std::uint32_t byteValue = 0U; byteValue < 256U; ++byteValue) {
        table[byteValue] = static_cast<std::uint8_t>(compactCoordinateBits2DReference(byteValue, 4U));
    }
    return table;
}

[[nodiscard]] consteval std::array<std::uint32_t, 8U> generateMorton3DShiftedSmallYTable() noexcept {
    std::array<std::uint32_t, 8U> table{};
    for (std::uint32_t coordinateY = 0U; coordinateY < 8U; ++coordinateY) {
        table[coordinateY] = dilateCoordinateBits3DReference(coordinateY, 3U) << 1U;
    }
    return table;
}

[[nodiscard]] consteval std::array<std::uint32_t, 256U> generateMorton3DDilatedByteTable() noexcept {
    std::array<std::uint32_t, 256U> table{};
    for (std::uint32_t byteValue = 0U; byteValue < 256U; ++byteValue) {
        table[byteValue] = dilateCoordinateBits3DReference(byteValue, 8U);
    }
    return table;
}

[[nodiscard]] consteval bool verifyMortonLookupTableInvariants(
    const std::array<std::uint8_t, 16U>& nibbleTable, const std::array<std::uint16_t, 256U>& dilatedByte2D,
    const std::array<std::uint8_t, 256U>& compactedByte2D, const std::array<std::uint32_t, 8U>& shiftedSmallY3D,
    const std::array<std::uint32_t, 256U>& dilatedByte3D) noexcept {
    for (std::uint32_t index = 0U; index < 16U; ++index) {
        if (static_cast<std::uint16_t>(nibbleTable[index]) != dilatedByte2D[index]) {
            return false;
        }
    }
    for (std::uint32_t index = 0U; index < 8U; ++index) {
        if (shiftedSmallY3D[index] != (dilatedByte3D[index] << 1U)) {
            return false;
        }
    }
    for (std::uint32_t byteValue = 0U; byteValue < 256U; ++byteValue) {
        const std::uint32_t dilated2D = static_cast<std::uint32_t>(dilatedByte2D[byteValue]);
        if ((dilated2D & ~morton2DCoordinateXMask) != 0U) {
            return false;
        }
        const std::uint32_t recoveredLow = compactedByte2D[dilated2D & 0xFFU];
        const std::uint32_t recoveredHigh = compactedByte2D[(dilated2D >> 8U) & 0xFFU];
        if ((recoveredLow | (recoveredHigh << 4U)) != byteValue) {
            return false;
        }
        if ((dilatedByte3D[byteValue] & ~morton3DCoordinateXMask) != 0U) {
            return false;
        }
    }
    return true;
}

} // namespace detail

// Compact 16-entry .rodata table for 4-bit 2D Morton dilation (covers 0..15 tile coordinates in 128x128 & 64x64 rings).
inline constexpr std::array<std::uint8_t, 16U> morton2DDilatedNibbleTable =
    detail::generateMorton2DDilatedNibbleTable();

// Full 256-entry .rodata table (512 B) for 8-bit -> 16-bit 2D Morton bit dilation.
inline constexpr std::array<std::uint16_t, 256U> morton2DDilatedByteTable = detail::generateMorton2DDilatedByteTable();

// Full 256-entry .rodata table (256 B) for 8-bit -> 4-bit 2D Morton bit compaction.
inline constexpr std::array<std::uint8_t, 256U> morton2DCompactedByteTable =
    detail::generateMorton2DCompactedByteTable();

// Compact 8-entry .rodata table for 3-bit Y-axis 3D Morton dilation shifted left by 1 (micro-brick Y in 0..7).
inline constexpr std::array<std::uint32_t, 8U> morton3DShiftedSmallYTable =
    detail::generateMorton3DShiftedSmallYTable();

// Full 256-entry .rodata table (1,024 B) for 8-bit -> 24-bit 3D Morton bit dilation.
inline constexpr std::array<std::uint32_t, 256U> morton3DDilatedByteTable = detail::generateMorton3DDilatedByteTable();

static_assert(detail::verifyMortonLookupTableInvariants(morton2DDilatedNibbleTable, morton2DDilatedByteTable,
                                                        morton2DCompactedByteTable, morton3DShiftedSmallYTable,
                                                        morton3DDilatedByteTable));

} // namespace derivean::terrain::spatialLayout
