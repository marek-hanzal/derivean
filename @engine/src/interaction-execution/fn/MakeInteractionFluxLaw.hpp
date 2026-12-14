#pragma once

#include "interaction-execution/fn/ReadInteractionNeighborhoods.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include <cstddef>
#include <expected>
#include <functional>
#include <span>
#include <string>
#include <utility>

namespace derivean::engine::interaction {
namespace detail {
[[nodiscard]] std::expected<void, std::string> validateInteractionFluxSelections(
    const world::MatterView& source, std::span<const simulation::InteractionNeighborhood> neighborhoods,
    const simulation::refinement::RefinementFluxBatch& batch);
} // namespace detail

// Borrow an idle neighborhood queue, distinct from the queue executing S03. Both stages receive the same
// immutable trial view and exact occurrence. The assembled batch is the only result that leaves the call.
template <class Queue, class Plan, class Propose>
[[nodiscard]] simulation::refinement::RefinementFluxLaw makeInteractionFluxLaw(Queue& neighborhoodQueue,
                                                                               std::size_t maximumQueries, Plan plan,
                                                                               Propose propose) {
    return [&neighborhoodQueue, maximumQueries, plan = std::move(plan), propose = std::move(propose)](
               const world::MatterView& source, const simulation::graph::CalculationContext& occurrence)
               -> std::expected<simulation::refinement::RefinementFluxBatch, std::string> {
        auto queries = std::invoke(plan, source, occurrence);
        if (!queries) {
            return std::unexpected(std::move(queries.error()));
        }
        if (queries->size() > maximumQueries) {
            return std::unexpected("interaction neighborhood query limit exhausted");
        }
        auto neighborhoods = readInteractionNeighborhoods(neighborhoodQueue, source, *queries);
        if (!neighborhoods) {
            return std::unexpected(std::move(neighborhoods.error()));
        }
        auto batch = std::invoke(propose, source, occurrence, std::span{std::as_const(*neighborhoods)});
        if (!batch) {
            return std::unexpected(std::move(batch.error()));
        }
        if (auto valid = detail::validateInteractionFluxSelections(source, *neighborhoods, *batch); !valid) {
            return std::unexpected(std::move(valid.error()));
        }
        return batch;
    };
}
} // namespace derivean::engine::interaction
