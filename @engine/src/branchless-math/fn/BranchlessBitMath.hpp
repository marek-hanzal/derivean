// Portable C++23 branchless bit-masking, IEEE-754 std::bit_cast sign/canonicalization helpers, exact floor division
// by powers of two, and bit-exact IEEE-754 binary16 <-> binary32 conversion without branches or libm calls.
// Credits: Warren (2012) Hacker's Delight (2nd ed., Ch. 2); Fog (2024) Optimizing Software in C++ (docs/credits.md).
#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"

#include <bit>
#include <cstdint>

namespace derivean::engine::branchlessMath {

[[nodiscard]] constexpr std::uint32_t conditionMaskUint32(bool condition) noexcept {
    return 0U - static_cast<std::uint32_t>(condition);
}

[[nodiscard]] constexpr std::uint64_t conditionMaskUint64(bool condition) noexcept {
    return 0ULL - static_cast<std::uint64_t>(condition);
}

[[nodiscard]] constexpr std::uint8_t conditionMaskUint8(bool condition) noexcept {
    return static_cast<std::uint8_t>(0U - static_cast<std::uint32_t>(condition));
}

[[nodiscard]] constexpr std::uint32_t selectBitsMaskedUint32(std::uint32_t conditionMaskBits,
                                                             std::uint32_t whenTrueBits,
                                                             std::uint32_t whenFalseBits) noexcept {
    return whenFalseBits ^ ((whenTrueBits ^ whenFalseBits) & conditionMaskBits);
}

[[nodiscard]] constexpr std::uint64_t selectBitsMaskedUint64(std::uint64_t conditionMaskBits,
                                                             std::uint64_t whenTrueBits,
                                                             std::uint64_t whenFalseBits) noexcept {
    return whenFalseBits ^ ((whenTrueBits ^ whenFalseBits) & conditionMaskBits);
}

[[nodiscard]] constexpr std::uint32_t conditionalBitOrUint32(std::uint32_t baseMaskBits, bool enableCondition,
                                                             std::uint32_t flagBitMask) noexcept {
    return baseMaskBits | (conditionMaskUint32(enableCondition) & flagBitMask);
}

[[nodiscard]] constexpr std::uint64_t conditionalBitOrUint64(std::uint64_t baseMaskBits, bool enableCondition,
                                                             std::uint64_t flagBitMask) noexcept {
    return baseMaskBits | (conditionMaskUint64(enableCondition) & flagBitMask);
}

[[nodiscard]] constexpr std::uint32_t signBitMaskFloat(float sampleValue) noexcept {
    return std::bit_cast<std::uint32_t>(sampleValue) & 0x80000000U;
}

[[nodiscard]] constexpr std::uint64_t signBitMaskDouble(double sampleValue) noexcept {
    return std::bit_cast<std::uint64_t>(sampleValue) & 0x8000000000000000ULL;
}

[[nodiscard]] constexpr float clearSignBitFloat(float sampleValue) noexcept {
    return std::bit_cast<float>(std::bit_cast<std::uint32_t>(sampleValue) & 0x7FFFFFFFU);
}

[[nodiscard]] constexpr double clearSignBitDouble(double sampleValue) noexcept {
    return std::bit_cast<double>(std::bit_cast<std::uint64_t>(sampleValue) & 0x7FFFFFFFFFFFFFFFULL);
}

[[nodiscard]] constexpr float copySignBitBranchlessFloat(float magnitudeValue, float signSourceValue) noexcept {
    const std::uint32_t unsignedMagnitudeBits = std::bit_cast<std::uint32_t>(magnitudeValue) & 0x7FFFFFFFU;
    return std::bit_cast<float>(unsignedMagnitudeBits | signBitMaskFloat(signSourceValue));
}

[[nodiscard]] constexpr double copySignBitBranchlessDouble(double magnitudeValue, double signSourceValue) noexcept {
    const std::uint64_t unsignedMagnitudeBits = std::bit_cast<std::uint64_t>(magnitudeValue) & 0x7FFFFFFFFFFFFFFFULL;
    return std::bit_cast<double>(unsignedMagnitudeBits | signBitMaskDouble(signSourceValue));
}

[[nodiscard]] constexpr float negateIfBranchlessFloat(bool negateCondition, float sampleValue) noexcept {
    const std::uint32_t signToggleMask = static_cast<std::uint32_t>(negateCondition) << 31U;
    return std::bit_cast<float>(std::bit_cast<std::uint32_t>(sampleValue) ^ signToggleMask);
}

[[nodiscard]] constexpr double negateIfBranchlessDouble(bool negateCondition, double sampleValue) noexcept {
    const std::uint64_t signToggleMask = static_cast<std::uint64_t>(negateCondition) << 63U;
    return std::bit_cast<double>(std::bit_cast<std::uint64_t>(sampleValue) ^ signToggleMask);
}

[[nodiscard]] constexpr std::uint32_t canonicalizeFiniteNonZeroFloatBits(float sampleValue) noexcept {
    const bool keepOriginalBits = isFiniteFloatBranchless(sampleValue) & (sampleValue != 0.0f);
    return std::bit_cast<std::uint32_t>(sampleValue) & conditionMaskUint32(keepOriginalBits);
}

[[nodiscard]] constexpr std::uint64_t canonicalizeFiniteNonZeroDoubleBits(double sampleValue) noexcept {
    const bool keepOriginalBits = isFiniteDoubleBranchless(sampleValue) & (sampleValue != 0.0);
    return std::bit_cast<std::uint64_t>(sampleValue) & conditionMaskUint64(keepOriginalBits);
}

// Branchless exact mathematical floor(signedCoordinate / 2^shiftBitCount) using unsigned complement shift so zero
// signed bitwise operations occur while lowering to a single arithmetic right shift on ARM64/x86-64.
[[nodiscard]] constexpr std::int32_t floorDivideSignedByPowerOfTwo(std::int32_t signedCoordinate,
                                                                   std::uint32_t shiftBitCount) noexcept {
    const std::uint32_t signMaskBits = conditionMaskUint32(signedCoordinate < 0);
    const std::uint32_t unsignedCoordinate = static_cast<std::uint32_t>(signedCoordinate);
    return static_cast<std::int32_t>(((unsignedCoordinate ^ signMaskBits) >> shiftBitCount) ^ signMaskBits);
}

// Overflow-free branchless absolute value of int32_t returning uint32_t (handles INT32_MIN without signed overflow).
[[nodiscard]] constexpr std::uint32_t absoluteSignedInt32ToUint32Branchless(std::int32_t signedValue) noexcept {
    const std::uint32_t signMaskBits = conditionMaskUint32(signedValue < 0);
    return (static_cast<std::uint32_t>(signedValue) ^ signMaskBits) - signMaskBits;
}

// Branchless bit-exact IEEE-754 binary16 -> binary32 decoder across all 65,536 encodings (+0, -0, subnormals, normals,
// infinities, and NaN payloads) using exact Sterbenz magic-bias subtraction for subnormals.
[[nodiscard]] constexpr float decodeBinary16ToFloatBranchless(std::uint16_t binary16Bits) noexcept {
    const auto rawHalfBits = static_cast<std::uint32_t>(binary16Bits);
    const std::uint32_t signBitMask = (rawHalfBits & 0x8000U) << 16U;
    const std::uint32_t exponentField = (rawHalfBits >> 10U) & 0x1FU;
    const std::uint32_t mantissaField = rawHalfBits & 0x03FFU;

    constexpr std::uint32_t subnormalMagicExponentBits = 0x3F000000U;
    const float subnormalMagnitude = std::bit_cast<float>(subnormalMagicExponentBits | mantissaField) -
                                     std::bit_cast<float>(subnormalMagicExponentBits);
    const std::uint32_t zeroOrSubnormalBits = signBitMask | std::bit_cast<std::uint32_t>(subnormalMagnitude);

    const std::uint32_t normalBits = signBitMask | ((exponentField + 112U) << 23U) | (mantissaField << 13U);
    const std::uint32_t infinityOrNanBits = signBitMask | 0x7F800000U | (mantissaField << 13U);

    const std::uint32_t normalOrSpecialBits =
        selectBitsMaskedUint32(conditionMaskUint32(exponentField == 31U), infinityOrNanBits, normalBits);
    const std::uint32_t resolvedFloatBits =
        selectBitsMaskedUint32(conditionMaskUint32(exponentField == 0U), zeroOrSubnormalBits, normalOrSpecialBits);
    return std::bit_cast<float>(resolvedFloatBits);
}

// Branchless IEEE-754 binary32 -> binary16 encoder using round-to-nearest-even across all finite normal and subnormal
// values (100% bit-exact round-trip across all 63,488 finite binary16 bit patterns), saturating overflow
// (|floatValue| >= 65520.0f) and non-finite inputs (+/-Inf, NaN) to +/-65504 (0x7BFF / 0xFBFF) with zero branches and
// zero undefined shifts.
[[nodiscard]] constexpr std::uint16_t encodeFloatToBinary16Branchless(float floatValue) noexcept {
    const std::uint32_t rawFloatBits = std::bit_cast<std::uint32_t>(floatValue);
    const std::uint32_t signBitMask = (rawFloatBits >> 16U) & 0x8000U;
    const std::int32_t shiftedExponent = static_cast<std::int32_t>((rawFloatBits >> 23U) & 0xFFU) - 112;
    const std::uint32_t mantissaField = rawFloatBits & 0x007FFFFFU;

    // Subnormal magnitude in units of 2^-24 is (mantissaField | 0x00800000U) / 2^(14 - shiftedExponent).
    // Clamping shiftedExponent into [-10, 0] keeps subnormalRightShift strictly in [14, 24] (zero undefined shifts).
    const std::int32_t clampedSubnormalExponent = selectBranchlessInt32(
        shiftedExponent < -10, -10, selectBranchlessInt32(shiftedExponent > 0, 0, shiftedExponent));
    const auto subnormalRightShift = static_cast<std::uint32_t>(14 - clampedSubnormalExponent);
    const std::uint32_t fullSubnormalMantissa = mantissaField | 0x00800000U;
    const std::uint32_t subnormalLeastSignificantBit = (fullSubnormalMantissa >> subnormalRightShift) & 1U;
    const std::uint32_t subnormalRoundingBias =
        ((1U << (subnormalRightShift - 1U)) - 1U) + subnormalLeastSignificantBit;
    const std::uint32_t roundedSubnormalBits = (fullSubnormalMantissa + subnormalRoundingBias) >> subnormalRightShift;
    const std::uint32_t subnormalResult = signBitMask | roundedSubnormalBits;

    const std::uint32_t normalLeastSignificantBit = (mantissaField >> 13U) & 1U;
    const std::uint32_t roundedMantissa = (mantissaField + 0x00000FFFU + normalLeastSignificantBit) >> 13U;
    const auto clampedNormalExponent = static_cast<std::uint32_t>(selectBranchlessInt32(
        shiftedExponent < 1, 1, selectBranchlessInt32(shiftedExponent > 31, 31, shiftedExponent)));
    const std::uint32_t normalMagnitudeBits = (clampedNormalExponent << 10U) + roundedMantissa;
    const std::uint32_t normalResult = signBitMask | normalMagnitudeBits;
    const std::uint32_t saturatedResult = signBitMask | 0x7BFFU;

    const bool saturatesToMaximumFinite = (shiftedExponent >= 31) | (normalMagnitudeBits >= 0x7C00U);
    const std::uint32_t underflowOrSubnormalBits =
        selectBitsMaskedUint32(conditionMaskUint32(shiftedExponent < -10), signBitMask, subnormalResult);
    const std::uint32_t normalOrSaturatedBits =
        selectBitsMaskedUint32(conditionMaskUint32(saturatesToMaximumFinite), saturatedResult, normalResult);
    const std::uint32_t resolvedHalfBits = selectBitsMaskedUint32(conditionMaskUint32(shiftedExponent <= 0),
                                                                  underflowOrSubnormalBits, normalOrSaturatedBits);
    return static_cast<std::uint16_t>(resolvedHalfBits);
}

} // namespace derivean::engine::branchlessMath
