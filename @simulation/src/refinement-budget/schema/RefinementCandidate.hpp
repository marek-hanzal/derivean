#pragma once
#include "refinement-budget/schema/RefinementCost.hpp"
#include "refinement-request/schema/AccuracyRequest.hpp"
#include <cstddef>
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementCandidate {
    AccuracyRequest request;
    RefinementCost cost;
    // Indices into the complete frozen candidate set passed to selectRefinements.
    std::vector<std::size_t> dependencies;
};
} // namespace derivean::simulation::refinement
