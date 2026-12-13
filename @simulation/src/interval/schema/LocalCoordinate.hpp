#pragma once
#include "interval/schema/IntervalInteger.hpp"
#include <compare>

namespace derivean::simulation::interval {
struct LocalCoordinate {
    IntervalInteger numerator;
    IntervalInteger denominator;

    constexpr LocalCoordinate(std::uint64_t top, std::uint64_t bottom) : numerator{top}, denominator{bottom} {
    }

    constexpr LocalCoordinate(IntervalInteger top, IntervalInteger bottom) : numerator(top), denominator(bottom) {
    }
};

[[nodiscard]] bool operator==(LocalCoordinate left, LocalCoordinate right);
[[nodiscard]] std::partial_ordering operator<=>(LocalCoordinate left, LocalCoordinate right);
} // namespace derivean::simulation::interval
