#pragma once
#include <cstdint>

namespace derivean::simulation::graph {
struct PlannedInput {
    std::uint32_t node;
    std::uint32_t field;
    bool operator==(const PlannedInput&) const = default;
};
} // namespace derivean::simulation::graph
