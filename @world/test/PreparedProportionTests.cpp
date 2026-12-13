#include "SimulationTestSupport.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-flux/fn/PreparedProportion.hpp"

#include <cstdint>
#include <initializer_list>
#include <stdexcept>
#include <string>

namespace derivean::simulation::test {
namespace {

using namespace world;

struct Share {
    QuantityCount value;
    UnsignedCount numerator;
    QuantityCount expected;
};

void checkShares(int& failures, UnsignedCount denominator, std::initializer_list<Share> shares) {
    const auto prepared = flux::prepareProportion(denominator);
    for (const auto& [value, numerator, expected] : shares) {
        const auto actual = flux::proportion(value, numerator, prepared);
        const auto details = "Exact counts (hex) " + encodeCount(value) + " * " +
                             encodeCount(static_cast<QuantityCount>(numerator)) + " / " +
                             encodeCount(static_cast<QuantityCount>(denominator)) + " | expected " +
                             encodeCount(expected) + ", actual " + encodeCount(actual);
        requireSimulationCondition(failures, actual == expected, details.c_str());
    }
}

void checkPlanetaryShares(int& failures) {
    // Silicate prefixes through cell 2681 in the first spherical layer (panel width 42).
    // Reference results are round(Fraction(value * numerator, denominator)) with unbounded integers.
    constexpr auto count = [](std::uint64_t upper, std::uint64_t lower) {
        return static_cast<QuantityCount>((UnsignedCount{upper} << 64U) | lower);
    };
    constexpr auto totalVolume = count(0x3126a03122, 0xea8c806000000000);
    constexpr auto volumePrefix = count(0x983c8ed63, 0x281c102c00000000);
    constexpr auto totalMass = count(0x355a5afeef597, 0x222c000000000000);
    constexpr auto massPrefix = count(0xa54072f261b3, 0xcc5c213bb7746d95);
    checkShares(failures, totalVolume, {{totalMass, volumePrefix, massPrefix}});

    // Mass-weighted energy offsets for seeds 42 and 47 use the same mass denominator.
    checkShares(
        failures, totalMass,
        {{-count(0x411f111395263a, 0x4ff87d03fe8bce65), massPrefix, -count(0xc9b3d030d6efd, 0x508aa651dc54be23)},
         {count(0x233e3f6e024775, 0xdbd1723b78cc8f25), massPrefix, count(0x6d28e377c9e6f, 0x78bd55fcd08a4d67)}});
}

template <class Operation> bool rejectsArgument(Operation operation) {
    try {
        operation();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

} // namespace

int runPreparedProportionTests() {
    int failures = 0;
    constexpr UnsignedCount maximum = ~UnsignedCount{0};
    constexpr QuantityCount largest = static_cast<QuantityCount>(maximum >> 1U);
    constexpr QuantityCount smallest = -largest - 1;
    checkShares(failures, 1, {{smallest, 0, 0}, {smallest, 1, smallest}});
    checkShares(failures, 10,
                {{0, 3, 0}, {1, 4, 0}, {1, 5, 0}, {1, 6, 1}, {5, 5, 2}, {7, 5, 4}, {-5, 5, -2}, {-7, 5, -4}});

    // Straddle the word boundary in both the divisor and rounded quotient.
    constexpr QuantityCount word = UnsignedCount{1} << 64U;
    checkShares(failures, word - 1, {{2 * word - 1, word / 2, word + 1}});
    checkShares(failures, word, {{2 * word - 1, word / 2, word}});
    checkShares(failures, word + 1, {{2 * word - 1, word / 2, word - 1}});

    // The initial quotient digit is too small here. Rounded independently with exact fractions.
    checkShares(failures, 67, {{4 * word - 1, 12, 0xb7672a07a44c6afc}});

    // Wide ties and two 255-bit products with twice the remainder one below or above the divisor.
    constexpr QuantityCount quarter = UnsignedCount{1} << 126U;
    checkShares(failures, UnsignedCount{1} << 127U, {{largest, quarter, quarter}, {2 - largest, quarter, 2 - quarter}});
    checkShares(
        failures, maximum,
        {{largest, maximum - 1, largest}, {smallest, maximum - 1, smallest + 1}, {smallest, maximum, smallest}});
    checkPlanetaryShares(failures);

    requireSimulationCondition(failures, rejectsArgument([] {
                                   (void)flux::prepareProportion(0);
                               }),
                               "Preparing a zero denominator throws invalid_argument");
    const auto prepared = flux::prepareProportion(maximum - 1);
    requireSimulationCondition(failures, rejectsArgument([&] {
                                   (void)flux::proportion(0, maximum, prepared);
                               }),
                               "A numerator one above the denominator throws invalid_argument even for zero stock");
    return failures;
}

} // namespace derivean::simulation::test
