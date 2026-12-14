#pragma once
#include "refinement-budget/schema/FrozenRefinement.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
[[nodiscard]] std::expected<std::vector<FrozenRefinement>, std::string> freezeRefinements(
    std::span<const RefinementCandidate> candidates);
} // namespace derivean::simulation::refinement
