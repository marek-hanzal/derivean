#include "motion-balance-integral/fn/BulkKineticEnergy.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::motion::detail {
namespace {
using world::Integer;

world::EndpointSum roundedUnits(const Integer& dividend, const Integer& divisor) {
    Integer quotient, remainder;
    boost::multiprecision::divide_qr(dividend, divisor, quotient, remainder);
    remainder <<= 1;
    if (remainder > divisor || (remainder == divisor && boost::multiprecision::bit_test(quotient, 0))) {
        ++quotient;
    }
    constexpr int largestExponent = std::numeric_limits<double>::max_exponent - world::EndpointSum::unitExponent;
    // At the midpoint above the largest finite binary64 value, ties round toward infinity.
    static const Integer overflow = world::powerOfTwo(largestExponent) -
                                    world::powerOfTwo(largestExponent - std::numeric_limits<double>::digits - 1);
    if (quotient == 0 || quotient >= overflow) {
        return {{}, false};
    }
    return {world::EndpointSum::Integer(quotient)};
}
} // namespace

world::EndpointSum bulkKineticEnergy(world::Vector3Double momentum, double massKilograms) {
    if (momentum == world::Vector3Double{}) {
        return {};
    }
    // With P_i = p_i 2^e and m = a 2^f, K = (sum p_i² / a) 2^(2e-f-1).
    // Only the differences of momentum exponents affect the integer square.
    constexpr int digits = std::numeric_limits<double>::digits;
    const auto significand = [](double value, int& exponent) {
        const double fraction = std::frexp(std::abs(value), &exponent);
        exponent -= digits;
        return static_cast<std::uint64_t>(std::ldexp(fraction, digits));
    };
    const std::array components{momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ};
    std::array<int, 3> exponents{};
    std::array<std::uint64_t, 3> parts{};
    int common = std::numeric_limits<int>::max();
    for (std::size_t axis = 0; axis < components.size(); ++axis) {
        parts[axis] = significand(components[axis], exponents[axis]);
        if (parts[axis] != 0) {
            common = std::min(common, exponents[axis]);
        }
    }
    Integer square = 0;
    for (std::size_t axis = 0; axis < components.size(); ++axis) {
        if (parts[axis] != 0) {
            square += (Integer(parts[axis]) * parts[axis]) << (2 * (exponents[axis] - common));
        }
    }
    int massExponent = 0;
    Integer mass = significand(massKilograms, massExponent);
    const int shift = 2 * common - massExponent - 1 - world::EndpointSum::unitExponent;
    square <<= std::max(shift, 0);
    mass <<= std::max(-shift, 0);
    return roundedUnits(square, mass);
}

world::EndpointSum bulkKineticEnergy(const boost::multiprecision::cpp_rational& joules) {
    if (joules == 0) {
        return {};
    }
    return roundedUnits(numerator(joules) << -world::EndpointSum::unitExponent, denominator(joules));
}
} // namespace derivean::simulation::motion::detail
