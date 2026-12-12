#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

namespace derivean::world::flux {

// Round value * numerator / denominator to nearest, ties to even.
// The ratio must lie in [0,1]. Long division folds each product bit into the
// remainder before the next shift. Only the quotient needs to fit the result.
inline QuantityCount proportion(QuantityCount value, UnsignedCount numerator, UnsignedCount denominator) {
    if (numerator == denominator) {
        return value;
    }
    const auto magnitude = value < 0 ? -static_cast<UnsignedCount>(value) : static_cast<UnsignedCount>(value);
    UnsignedCount quotient{}, remainder{};
    const auto add = [&](UnsignedCount increment) {
        if (remainder >= denominator - increment) {
            remainder -= denominator - increment;
            ++quotient;
        } else {
            remainder += increment;
        }
    };
    UnsignedCount product{};
    if (!__builtin_mul_overflow(magnitude, numerator, &product)) {
        quotient = product / denominator;
        remainder = product % denominator;
    } else {
        for (unsigned remaining = 128; remaining > 0; --remaining) {
            quotient <<= 1u;
            add(remainder);
            if ((magnitude >> (remaining - 1u)) & 1u) {
                add(numerator);
            }
        }
    }
    if (remainder > denominator - remainder || (remainder == denominator - remainder && (quotient & 1u))) {
        ++quotient;
    }
    return static_cast<QuantityCount>(value < 0 ? -quotient : quotient);
}

} // namespace derivean::world::flux
