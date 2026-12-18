#pragma once
#include <cstdint>

namespace derivean::simulation::interval {
// Least significant word first.
struct IntervalInteger {
    std::uint64_t lower = 0;
    std::uint64_t upper = 0;

    bool operator==(const IntervalInteger&) const = default;
};
} // namespace derivean::simulation::interval
