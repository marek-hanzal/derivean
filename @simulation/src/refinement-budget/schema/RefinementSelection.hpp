#pragma once
#include "refinement-budget/schema/RefinementCost.hpp"
#include <cstddef>
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementSelection {
    std::vector<std::size_t> selected;
    std::vector<std::size_t> deferred;
    RefinementCost used;
};
} // namespace derivean::simulation::refinement
