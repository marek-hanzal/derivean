#pragma once
#include "material-geometry/fn/RoundRational.hpp"
#include "matter/schema/EndpointSum.hpp"
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::world {
// Finite binary64 terms are signed integer multiples of 2^-1074 (Neal 2015, docs/credits.md).
inline void accumulate(EndpointSum& sum, double amount) {
    if (!std::isfinite(amount)) {
        sum.finite = false;
        return;
    }
    if (amount == 0) {
        return;
    }
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53 &&
                  std::numeric_limits<double>::max_exponent == 1024);
    constexpr auto fractionBits = static_cast<unsigned>(std::numeric_limits<double>::digits) - 1U;
    constexpr auto exponentBits = static_cast<unsigned>(std::numeric_limits<std::uint64_t>::digits) - fractionBits - 1U;
    constexpr std::uint64_t implicitBit = std::uint64_t{1} << fractionBits;
    constexpr std::uint64_t exponentMask = (std::uint64_t{1} << exponentBits) - 1;
    const auto bits = std::bit_cast<std::uint64_t>(amount);
    const auto exponent = (bits >> fractionBits) & exponentMask;
    const auto fraction = bits & (implicitBit - 1);
    EndpointSum::Integer contribution = fraction;
    if (exponent != 0) {
        contribution = 0;
        boost::multiprecision::bit_set(contribution, static_cast<unsigned>(exponent - 1));
        contribution *= implicitBit + fraction;
    }
    if (std::signbit(amount)) {
        sum.units -= contribution;
    } else {
        sum.units += contribution;
    }
}

[[nodiscard]] inline double combined(const EndpointSum& sum) {
    if (!sum.finite) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (sum.units == 0) {
        return 0;
    }
    static const auto denominator = world::powerOfTwo(-EndpointSum::unitExponent);
    return world::roundRatioToBinary64(world::Integer(sum.units), denominator);
}
} // namespace derivean::world
