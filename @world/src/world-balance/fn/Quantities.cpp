#include "world-balance/fn/Quantities.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::world {
namespace {

static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);

// Divide a magnitude by 2^shift, ties to even. Both callers discard 1..75 bits.
UnsignedCount roundedShift(UnsignedCount magnitude, unsigned shift) noexcept {
    const auto retained = magnitude >> shift;
    const auto tail = magnitude - (retained << shift);
    const auto half = UnsignedCount{1} << (shift - 1u);
    return retained + (tail > half || (tail == half && (retained & 1u)));
}

// Decode the binary64 significand before scaling. No native 128-bit floating conversion
// or signed shift is required, including on clang-cl.
bool quantize(double value, int fractionBits, QuantityCount& result) noexcept {
    if (value == 0.) {
        result = 0;
        return true;
    }
    const auto bits = std::bit_cast<std::uint64_t>(value);
    const int exponent = static_cast<int>((bits >> 52u) & 2047u) - 1023 + fractionBits;
    if (exponent < -1 || exponent > 127) {
        return false;
    }
    constexpr auto leading = std::uint64_t{1} << 52u;
    const UnsignedCount significand = leading | (bits & (leading - 1u));
    const auto magnitude = exponent < 52 ? roundedShift(significand, static_cast<unsigned>(52 - exponent))
                                         : significand << static_cast<unsigned>(exponent - 52);
    const bool negative = value < 0.;
    const auto signBit = UnsignedCount{1} << 127u;
    if (!magnitude || magnitude > signBit || (magnitude == signBit && !negative)) {
        return false;
    }
    result = static_cast<QuantityCount>(negative ? -magnitude : magnitude);
    return true;
}

double project(QuantityCount count, int fractionBits) noexcept {
    if (!count) {
        return 0.;
    }
    const auto raw = static_cast<UnsignedCount>(count);
    const auto magnitude = count < 0 ? -raw : raw;
    const auto upper = static_cast<std::uint64_t>(magnitude >> 64u);
    const int shift = upper ? static_cast<int>(std::bit_width(upper)) + 11 : 0;
    const auto significand =
        static_cast<std::uint64_t>(shift ? roundedShift(magnitude, static_cast<unsigned>(shift)) : magnitude);
    const auto value = std::ldexp(static_cast<double>(significand), shift - fractionBits);
    return count < 0 ? -value : value;
}

bool quantizeMomentum(Vector3Double value, std::array<QuantityCount, 3>& result) noexcept {
    return quantize(value.coordinateX, momentumFractionBits, result[0]) &&
           quantize(value.coordinateY, momentumFractionBits, result[1]) &&
           quantize(value.coordinateZ, momentumFractionBits, result[2]);
}

Vector3Double projectMomentum(const std::array<QuantityCount, 3>& counts) noexcept {
    return {project(counts[0], momentumFractionBits), project(counts[1], momentumFractionBits),
            project(counts[2], momentumFractionBits)};
}
} // namespace

std::optional<MaterialBalance> makeBalance(double massKilograms, double internalEnergyJoules,
                                           Vector3Double momentum) noexcept {
    MaterialBalance balance;
    if (!quantize(massKilograms, massFractionBits, balance.mass) ||
        !quantize(internalEnergyJoules, internalEnergyFractionBits, balance.internalEnergy) ||
        !quantizeMomentum(momentum, balance.momentum)) {
        return {};
    }
    return balance;
}

bool quantizeHeat(double joules, QuantityCount& counts) noexcept {
    constexpr double halfQuantum =
        0.5 / static_cast<double>(std::uint64_t{1} << static_cast<unsigned>(internalEnergyFractionBits));
    if (std::abs(joules) <= halfQuantum) {
        counts = 0;
        return true;
    }
    return quantize(joules, internalEnergyFractionBits, counts);
}

double wholeUnits(QuantityCount units) noexcept {
    return project(units, 0);
}

double massKilograms(const MaterialBalance& balance) noexcept {
    return project(balance.mass, massFractionBits);
}

double internalEnergyJoules(const MaterialBalance& balance) noexcept {
    return project(balance.internalEnergy, internalEnergyFractionBits);
}

Vector3Double momentumKilogramMetersPerSecond(const MaterialBalance& balance) noexcept {
    return projectMomentum(balance.momentum);
}

std::optional<AngularMomentum> makeAngularMomentum(Vector3Double kilogramSquareMetersPerSecond) noexcept {
    AngularMomentum momentum;
    if (!quantizeMomentum(kilogramSquareMetersPerSecond, momentum.counts)) {
        return {};
    }
    return momentum;
}

Vector3Double angularMomentumKilogramSquareMetersPerSecond(const AngularMomentum& momentum) noexcept {
    return projectMomentum(momentum.counts);
}

} // namespace derivean::world
