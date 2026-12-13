#pragma once

#include "world-balance/fn/Quantities.hpp"
#include "world-flux/fn/PreparedProportion.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::planet::counterflow {

// Energy of the final mass at an opening bound, rounded into the admissible interval.
// Equal masses need no projection. For a wide fractional product, the exact nearest
// share is at most half a count off, so reserve one count on the safe side.
inline world::QuantityCount boundEnergy(const world::MaterialBalance& source, world::QuantityCount mass, bool upper) {
    using world::QuantityCount;
    constexpr auto largest = std::numeric_limits<QuantityCount>::max();
    if (mass == source.mass) {
        return source.internalEnergy;
    }
    QuantityCount whole{};
    if (mass > source.mass && __builtin_mul_overflow(mass / source.mass, source.internalEnergy, &whole)) {
        return largest;
    }
    const auto remainder = mass < source.mass ? mass : mass % source.mass;
    if (!remainder) {
        return whole;
    }
    QuantityCount product{}, fraction{};
    if (!__builtin_mul_overflow(source.internalEnergy, remainder, &product)) {
        fraction = product / source.mass + (!upper && product % source.mass != 0);
    } else {
        const auto divisor = world::flux::prepareProportion(source.mass);
        fraction = world::flux::proportion(source.internalEnergy, remainder, divisor) + (upper ? -1 : 1);
    }
    return whole + std::min(fraction, largest - whole);
}

// Let B = 2^64 counts. A nonnegative count with high word h lies in
// [h, h+1) times B. Cross multiply the unfavorable endpoints to prove that
// the donor bound cannot limit any face, even after inward rounding.
// Otherwise the caller projects the full counts with boundEnergy.
inline bool coversRequests(const world::MaterialBalance& source, const world::MaterialBalance& result, bool increase,
                           double requestJoules, std::size_t faceCount) {
    // Each face posts at most floor(request in counts). For n <= 2^52
    // additions of nonnegative binary64 requests the sum retains at least
    // (1 - 2^-53)^n >= 1/2 of the exact sum. Scaling by powers of two is exact.
    constexpr double joulesPerWord = std::uint64_t{1} << static_cast<unsigned>(64 - world::internalEnergyFractionBits);
    const double words = requestJoules * (2. / joulesPerWord);
    if (faceCount > (std::uint64_t{1} << 52U) || !(words < 0x1p63)) {
        return false;
    }
    // One word each for truncating the request and result, and one for
    // the inward rounding of the extremum (at most 1.5 counts).
    const auto required = static_cast<std::uint64_t>(words) + 3;
    const auto high = [](world::QuantityCount value) {
        return static_cast<std::uint64_t>(static_cast<world::UnsignedCount>(value) >> 64U);
    };
    const world::UnsignedCount energy = high(source.internalEnergy);
    const world::UnsignedCount mass = high(source.mass);
    const auto target = high(result.internalEnergy);
    if (increase) {
        // The projected bound may saturate at the largest signed count.
        return required <= high(std::numeric_limits<world::QuantityCount>::max()) - target &&
               energy * high(result.mass) >= (mass + 1) * (target + required);
    }
    return target >= required && (energy + 1) * (high(result.mass) + 1) <= mass * (target - required);
}

} // namespace derivean::simulation::planet::counterflow
