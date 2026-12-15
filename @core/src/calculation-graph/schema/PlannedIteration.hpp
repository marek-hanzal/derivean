#pragma once

#include <cstdint>

namespace derivean::core::graph {

struct PlannedIteration {
    std::uint32_t previous;
    std::uint32_t initial;
    std::uint32_t next;
    bool operator==(const PlannedIteration&) const = default;
};

} // namespace derivean::core::graph
