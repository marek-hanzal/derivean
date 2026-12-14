#pragma once

#include "interaction-execution/fn/EvaluateInteractionSlots.hpp"
#include "interaction-neighborhood/fn/ReadInteractionNeighborhood.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::interaction {
namespace detail {
[[nodiscard]] std::vector<simulation::InteractionNeighborhoodQuery> uniqueNeighborhoodQueries(
    std::span<const simulation::InteractionNeighborhoodQuery> queries);
} // namespace detail

// Each exact query is read once per call. Call from the active law evaluation so that a new S03 pass, private
// remap, substep or restart cannot reuse readings. The queue must be idle and the matter view is immutable.
template <class Queue>
[[nodiscard]] std::expected<std::vector<simulation::InteractionNeighborhood>, std::string> readInteractionNeighborhoods(
    Queue& queue, const world::MatterView& source, std::span<const simulation::InteractionNeighborhoodQuery> queries) {
    const auto unique = detail::uniqueNeighborhoodQueries(queries);
    return evaluateInteractionSlots(queue, std::span{unique}, [&](const auto& query) {
        return simulation::readInteractionNeighborhood(source, query);
    });
}
} // namespace derivean::engine::interaction
