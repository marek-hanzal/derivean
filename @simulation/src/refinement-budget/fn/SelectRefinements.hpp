#pragma once
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-budget/schema/RefinementCost.hpp"
#include "refinement-budget/schema/RefinementSelection.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::refinement {
[[nodiscard]] std::expected<RefinementSelection, std::string> selectRefinements(
    std::span<const RefinementCandidate> candidates, RefinementCost limit);
} // namespace derivean::simulation::refinement
