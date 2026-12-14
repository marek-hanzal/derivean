#pragma once
#include "gravity-near/schema/RepeatedPair.hpp"
#include <cstddef>
#include <memory>

namespace derivean::simulation::gravity {
// One automatic traversal owns the table and both counters.
struct RepeatedGeometry {
    std::unique_ptr<RepeatedPair[]> pairs;
    std::size_t reusedInteractions{};
    std::size_t peakBytes{};
};
} // namespace derivean::simulation::gravity
