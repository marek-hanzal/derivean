#pragma once
#include "refinement-budget/schema/RefinementGroupInspection.hpp"
#include "refinement-graph/schema/RefinementOwnerSearch.hpp"
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::refinement {
[[nodiscard]] std::expected<RefinementGroupInspection, std::string> inspectRefinementOwners(
    RefinementOwnerSearch& search, std::span<const std::size_t> group, std::uint64_t availableTests);
} // namespace derivean::simulation::refinement
