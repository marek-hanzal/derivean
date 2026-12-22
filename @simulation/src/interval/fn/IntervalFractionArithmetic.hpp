#pragma once

#include "interval/schema/IntervalError.hpp"
#include "interval/schema/LocalCoordinate.hpp"
#include "interval/schema/RootMapping.hpp"

#include <array>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>

namespace derivean::simulation::interval::detail {

// Fixed 256-bit unsigned integer (little-endian 64-bit limbs) for exact 128-bit rational arithmetic.
struct Unsigned256 {
    std::array<std::uint64_t, 4> words{0U, 0U, 0U, 0U};

    constexpr bool operator==(const Unsigned256&) const noexcept = default;

    constexpr auto operator<=>(const Unsigned256& other) const noexcept {
        for (int index = 3; index >= 0; --index) {
            if (words[static_cast<std::size_t>(index)] != other.words[static_cast<std::size_t>(index)]) {
                return words[static_cast<std::size_t>(index)] <=> other.words[static_cast<std::size_t>(index)];
            }
        }
        return std::strong_ordering::equal;
    }
};

[[nodiscard]] Unsigned256 multiply128To256(time::Unsigned128 first, time::Unsigned128 second) noexcept;

[[nodiscard]] std::expected<IntervalFraction, IntervalError> toFraction(LocalCoordinate coordinate) noexcept;

[[nodiscard]] std::optional<IntervalFraction> multiplyFractions(IntervalFraction first,
                                                                IntervalFraction second) noexcept;

[[nodiscard]] std::optional<IntervalFraction> addFractions(IntervalFraction first, IntervalFraction second) noexcept;

[[nodiscard]] std::optional<IntervalFraction> subtractFractions(IntervalFraction first,
                                                                IntervalFraction second) noexcept;

[[nodiscard]] std::optional<IntervalFraction> divideFractions(IntervalFraction first, IntervalFraction second) noexcept;

[[nodiscard]] int compareFractions(IntervalFraction first, IntervalFraction second) noexcept;

} // namespace derivean::simulation::interval::detail
