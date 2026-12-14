#pragma once
#include <cstddef>

namespace derivean::simulation::gravity {
struct GravityStatistics {
    std::size_t selfInteractions{};
    std::size_t directPairs{};        // Unaggregated distinct pairs, including reuse.
    std::size_t mutualInteractions{}; // Accepted pairs of tree nodes.
    std::size_t representedPairs{};   // Distinct volume pairs covered by those nodes.
    std::size_t reusedInteractions{};
    std::size_t repeatedGeometryPeakBytes{};
};
} // namespace derivean::simulation::gravity
