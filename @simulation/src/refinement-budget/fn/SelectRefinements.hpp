#pragma once
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-budget/schema/RefinementCost.hpp"
#include "refinement-budget/schema/RefinementGroupInspection.hpp"
#include "refinement-budget/schema/RefinementSelection.hpp"
#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <span>
#include <string>

namespace derivean::simulation::refinement {
// Receives original indices of the canonical group representatives and the free work after reservation.
// An absent deferral reason accepts the group. An unexpected result fails the whole selection.
using InspectRefinementGroup =
    std::function<std::expected<RefinementGroupInspection, std::string>(std::span<const std::size_t>, std::uint64_t)>;

[[nodiscard]] std::expected<RefinementSelection, std::string> selectRefinements(
    std::span<const RefinementCandidate> candidates, RefinementCost limit,
    const InspectRefinementGroup& inspectGroup = {});
} // namespace derivean::simulation::refinement
