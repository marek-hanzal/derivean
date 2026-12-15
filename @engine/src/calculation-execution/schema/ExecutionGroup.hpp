#pragma once
#include "calculation-execution/schema/Activation.hpp"
#include "calculation-execution/schema/ClosingRequest.hpp"
#include "calculation-execution/schema/Delivery.hpp"
#include "calculation-execution/schema/PassResults.hpp"
#include "calculation-execution/schema/Subdivision.hpp"
#include "calculation-quantities/schema/CalculationDecision.hpp"
#include <string>

namespace derivean::engine::execution::detail {
// A stack of unprocessed right intervals is enough for depth-first, chronological refinement.
template <class Graph> struct ExecutionGroup {
    static constexpr std::size_t size = Graph::plan.nodes.size();
    std::vector<Activation> roots;
    std::vector<std::vector<Activation>> pending;
    std::array<Occurrence, size> occurrences{};
    // Original activation index in every pending sibling, including for a chain of unbound recipients.
    std::array<std::size_t, size> frameOwners{};
    std::array<bool, size> active{};
    std::array<bool, size> complete{};
    std::array<bool, size> previouslyComplete{};
    std::array<std::string, size> errors{};
    PassResults<Graph> results;
    PassResults<Graph> previous;
    // An empty accepted set also closes its endpoint. No set means the first interval.
    std::optional<std::vector<ClosingRequest>> closed;
    std::vector<ClosingRequest> closing;
    std::vector<Delivery> previousChanges;
    // Compare current forward causes before replaying a back edge from the preceding pass.
    std::vector<Delivery> previousDeliveries;
    // Keep each sender once, even when it emits many positions before the next trial binds it again.
    std::vector<Occurrence> feedbackSources;
    std::vector<Delivery> incoming;
    std::vector<Delivery> outgoing;
    std::optional<Subdivision> cut;
    std::optional<std::size_t> repeat;
    std::uint64_t iteration = 1;
    std::uint64_t generation = 0;
    bool accepted = false;
};
} // namespace derivean::engine::execution::detail
