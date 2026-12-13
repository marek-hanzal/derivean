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

int leadingZeros(UnsignedCount magnitude) noexcept {
    const auto upper = static_cast<std::uint64_t>(magnitude >> 64u);
    return upper ? std::countl_zero(upper) : 64 + std::countl_zero(static_cast<std::uint64_t>(magnitude));
}

// Both operands have bit 127 set. Align their ratio to [2^52, 2^53) before rounding.
// The top words give a binary64 estimate within a few units of the exact significand.
std::uint64_t roundedRatio(UnsignedCount numerator, UnsignedCount denominator, unsigned shift) noexcept {
    const auto leadingNumerator = static_cast<double>(static_cast<std::uint64_t>(numerator >> 64u));
    const auto leadingDenominator = static_cast<double>(static_cast<std::uint64_t>(denominator >> 64u));
    auto estimate = static_cast<std::uint64_t>(leadingNumerator / leadingDenominator * (std::uint64_t{1} << shift));

    // Compare 2 * scaled numerator with (2 * lower + 1) * denominator exactly.
    // Split at bit 64 so two 64-by-64 products suffice even for the widest counts.
    const auto roundsUp = [&](std::uint64_t lower) {
        const auto middle = 2 * lower + 1;
        const auto product = UnsignedCount{static_cast<std::uint64_t>(denominator)} * middle;
        const auto top = (denominator >> 64u) * middle + (product >> 64u);
        const auto target = numerator >> (63u - shift);
        if (target != top) {
            return target > top;
        }
        const auto tail = static_cast<std::uint64_t>(numerator << (shift + 1u));
        const auto bottom = static_cast<std::uint64_t>(product);
        return tail > bottom || (tail == bottom && (lower & 1u));
    };
    while (roundsUp(estimate)) {
        ++estimate;
    }
    while (!roundsUp(estimate - 1)) {
        --estimate;
    }
    return estimate;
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

bool quantizeMass(double kilograms, QuantityCount& counts) noexcept {
    constexpr double halfQuantum =
        0.5 / static_cast<double>(std::uint64_t{1} << static_cast<unsigned>(massFractionBits));
    if (std::abs(kilograms) <= halfQuantum) {
        counts = 0;
        return true;
    }
    return quantize(kilograms, massFractionBits, counts);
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

double specificEnergyJoulesPerKilogram(QuantityCount energyCounts, QuantityCount massCounts) noexcept {
    if (massCounts <= 0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (!energyCounts) {
        return 0.;
    }
    const auto raw = static_cast<UnsignedCount>(energyCounts);
    const auto energy = energyCounts < 0 ? -raw : raw;
    const auto mass = static_cast<UnsignedCount>(massCounts);
    const int energyShift = leadingZeros(energy);
    const int massShift = leadingZeros(mass);
    const auto numerator = energy << static_cast<unsigned>(energyShift);
    const auto denominator = mass << static_cast<unsigned>(massShift);
    const bool belowOne = numerator < denominator;
    const auto significand = roundedRatio(numerator, denominator, belowOne ? 53u : 52u);
    const int exponent = massShift - energyShift - belowOne + massFractionBits - internalEnergyFractionBits;
    // The full significand adds one to the biased exponent, two if rounding carries.
    // All nonzero ratios are normal, with exponent between -109 and 145.
    const auto biased = static_cast<std::uint64_t>(1023 + exponent - 1);
    const auto sign = static_cast<std::uint64_t>(energyCounts < 0) << 63u;
    return std::bit_cast<double>(sign | ((biased << 52u) + significand));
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
