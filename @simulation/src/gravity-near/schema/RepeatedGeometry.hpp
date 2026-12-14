#pragma once
#include "gravity-near/schema/RepeatedPair.hpp"
#include <array>
#include <cstddef>
#include <memory>

namespace derivean::simulation::gravity {
// One automatic traversal owns the table and both counters.
struct RepeatedGeometry {
    std::array<std::unique_ptr<RepeatedPair[]>, 257> buckets;
    std::size_t reusedInteractions{};
    std::size_t peakBytes{}; // Allocated bucket payload, excluding this object and allocator overhead.
};
} // namespace derivean::simulation::gravity
