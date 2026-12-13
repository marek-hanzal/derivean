#pragma once
#include <cstdint>

namespace derivean::simulation::interval {
// Least significant word first. Keep multiprecision headers out of the graph declarations.
struct IntervalInteger {
    std::uint64_t lower = 0;
    std::uint64_t upper = 0;

    bool operator==(const IntervalInteger&) const = default;
};
} // namespace derivean::simulation::interval
