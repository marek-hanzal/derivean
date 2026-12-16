#pragma once

#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::render::world {

// Converts a finite IEEE-754 binary32 scalar clamped within half-precision range into binary16 bits
// using round-to-nearest-even without overflow to infinity or not-a-number.
[[nodiscard]] inline std::uint16_t encodeSinglePrecisionToHalfBits(float value) noexcept {
    if (!std::isfinite(value)) {
        return 0U;
    }
    const float clamped = std::clamp(value, -surfaceClipmapMaximumHalfFloatValue, surfaceClipmapMaximumHalfFloatValue);
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(clamped);
    const std::uint16_t signBit = static_cast<std::uint16_t>((bits >> 16U) & 0x8000U);
    const std::uint32_t magnitudeBits = bits & 0x7FFFFFFFU;
    if (magnitudeBits < 0x33000000U) {
        return signBit;
    }
    if (magnitudeBits < 0x38800000U) {
        const std::uint32_t exponent = (magnitudeBits >> 23U);
        const std::uint32_t mantissa = (magnitudeBits & 0x007FFFFFU) | 0x00800000U;
        const std::uint32_t shift = 113U - exponent;
        const std::uint32_t roundingBias = (1U << (shift + 12U)) - 1U + ((mantissa >> (shift + 13U)) & 1U);
        const std::uint16_t subnormalMantissa = static_cast<std::uint16_t>((mantissa + roundingBias) >> (shift + 13U));
        return static_cast<std::uint16_t>(signBit | subnormalMantissa);
    }
    const std::uint32_t rebiasedExponent = ((magnitudeBits >> 23U) - 112U);
    const std::uint32_t roundingBias = 0x00000FFFU + ((magnitudeBits >> 13U) & 1U);
    const std::uint32_t roundedMantissa = (magnitudeBits & 0x007FFFFFU) + roundingBias;
    const std::uint32_t finalExponent = rebiasedExponent + (roundedMantissa >> 23U);
    if (finalExponent >= 31U) {
        return static_cast<std::uint16_t>(signBit | 0x7BFFU);
    }
    return static_cast<std::uint16_t>(signBit | (finalExponent << 10U) | ((roundedMantissa >> 13U) & 0x03FFU));
}

} // namespace derivean::render::world
