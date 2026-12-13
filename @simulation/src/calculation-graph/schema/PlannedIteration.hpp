#pragma once
#include <cstdint>

namespace derivean::simulation::graph {
struct PlannedIteration {
    std::uint32_t previous;
    std::uint32_t initial;
    std::uint32_t next;
    bool operator==(const PlannedIteration&) const = default;
};
} // namespace derivean::simulation::graph
