#pragma once
#include "motion-accuracy-contact/schema/MixedContact.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include <span>
#include <stop_token>

namespace derivean::simulation::motion::accuracy {
[[nodiscard]] std::expected<std::vector<refinement::RefinementCandidate>, std::string> contactRefinements(
    const world::MatterView& matter, const graph::CalculationContext& context, std::span<const MixedContact> contacts,
    std::size_t maximumResultPoints, std::stop_token cancellation);
} // namespace derivean::simulation::motion::accuracy
