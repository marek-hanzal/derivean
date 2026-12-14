#pragma once
#include "refinement-budget/schema/RefinementCost.hpp"
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementSelection {
    std::vector<std::size_t> selected;
    std::vector<std::size_t> deferred;
    RefinementCost used;
    std::uint64_t inspectionWork = 0;
    // Same order as deferred.
    std::vector<std::string> deferredReasons{};
};
} // namespace derivean::simulation::refinement
