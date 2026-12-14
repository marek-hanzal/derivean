#pragma once
#include <cstdint>

namespace derivean::simulation::refinement {
struct RefinementCost {
    std::uint64_t work;
    std::uint64_t stateBytes;
};
} // namespace derivean::simulation::refinement
