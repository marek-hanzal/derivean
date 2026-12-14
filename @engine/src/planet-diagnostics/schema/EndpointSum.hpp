#pragma once
#include <boost/multiprecision/cpp_int.hpp>
#include <cstddef>
#include <limits>

namespace derivean::engine::planetDiagnostics::detail {
struct EndpointSum {
    static constexpr int unitExponent = std::numeric_limits<double>::min_exponent - std::numeric_limits<double>::digits;
    // The highest finite term is below 2^1024 and each of the two arrays has fewer than 2^sizeDigits terms.
    static constexpr unsigned capacity =
        std::numeric_limits<double>::max_exponent - unitExponent + std::numeric_limits<std::size_t>::digits + 1;
    using Integer = boost::multiprecision::number<boost::multiprecision::cpp_int_backend<
        capacity, capacity, boost::multiprecision::signed_magnitude, boost::multiprecision::unchecked, void>>;
    Integer units;
};
} // namespace derivean::engine::planetDiagnostics::detail
