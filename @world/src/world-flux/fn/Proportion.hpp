#pragma once

#include "world-balance/schema/MaterialBalance.hpp"
#include <cstdint>

namespace derivean::world::flux {

// Round value * numerator / denominator to nearest, ties to even.
// The ratio must lie in [0,1]. A wide product uses base 2^32 long division.
// Only the trial digit uses binary64. The exact 160-bit residual corrects
// either rounding direction before the next digit or final tie decision.
inline QuantityCount proportion(QuantityCount value, UnsignedCount numerator, UnsignedCount denominator) {
    if (numerator == denominator) {
        return value;
    }
    const auto magnitude = value < 0 ? -static_cast<UnsignedCount>(value) : static_cast<UnsignedCount>(value);
    UnsignedCount quotient{}, remainder{};
    UnsignedCount product{};
    if (!__builtin_mul_overflow(magnitude, numerator, &product)) {
        quotient = product / denominator;
        remainder = product % denominator;
    } else {
        const auto upperProduct = [](UnsignedCount value, std::uint64_t digit) {
            const auto carry = (static_cast<UnsignedCount>(static_cast<std::uint64_t>(value)) * digit) >> 64u;
            return static_cast<std::uint64_t>(((value >> 64u) * digit + carry) >> 64u);
        };
        const double divisor = static_cast<double>(denominator);
        const double multiplier = static_cast<double>(numerator);
        for (unsigned bits = 128; bits; bits -= 32) {
            const unsigned shift = bits - 32;
            const auto limb = static_cast<std::uint32_t>(magnitude >> shift);
            // The exact digit is below 2^32. The estimate can be 2^32,
            // but its absolute error before truncation is below 2^-17.
            auto digit =
                static_cast<std::uint64_t>((static_cast<double>(remainder) * 0x1p32 + multiplier * limb) / divisor);
            auto high = static_cast<std::int64_t>(remainder >> 96u);
            const auto low = remainder << 32u;
            remainder = low + numerator * limb;
            high += static_cast<std::int64_t>(upperProduct(numerator, limb)) + (remainder < low);
            const auto subtraction = denominator * digit;
            high -= static_cast<std::int64_t>(upperProduct(denominator, digit)) + (remainder < subtraction);
            remainder -= subtraction;
            if (high < 0) {
                --digit;
                remainder += denominator;
            } else if (high || remainder >= denominator) {
                ++digit;
                remainder -= denominator;
            }
            quotient = (quotient << 32u) + digit;
        }
    }
    if (remainder > denominator - remainder || (remainder == denominator - remainder && (quotient & 1u))) {
        ++quotient;
    }
    return static_cast<QuantityCount>(value < 0 ? -quotient : quotient);
}

} // namespace derivean::world::flux
