#pragma once
#include "calculation-execution/fn/RouteChanges.hpp"
#include <format>

namespace derivean::engine::execution::detail {
inline std::string boundaryText(const interval::Interval& frame, interval::LocalCoordinate endpoint) {
    const auto number = [](interval::IntervalInteger value) {
        return value.upper ? std::format("0x{:x}{:016x}", value.upper, value.lower) : std::to_string(value.lower);
    };
    const auto coordinate = interval::positionIdentity({frame, endpoint}).value().coordinate;
    return number(coordinate.numerator) + "/" + number(coordinate.denominator);
}

// Validation sees one combined projection. List its inputs without replaying bindings for attribution.
template <class Graph>
Evaluation rejectValidation(const std::vector<ExecutionGroup<Graph>>& groups, const std::string& reason) {
    std::string participants;
    const Occurrence* only = nullptr;
    const Occurrence* balance = nullptr;
    std::size_t count = 0;
    std::size_t balances = 0;
    for (const auto& group : groups) {
        for (const auto& entry : group.occurrences) {
            if (!entry.interval || !group.complete[entry.node]) {
                continue;
            }
            const auto& node = Graph::plan.nodes[entry.node];
            ++count;
            only = &entry;
            if (node.stock != graph::noIndex) {
                ++balances;
                balance = &entry;
            }
            participants += std::format(" [group {} area {} node {} interval {}..{} iteration {}]", entry.group,
                                        entry.area, node.name, boundaryText(entry.interval, {0, 1}),
                                        boundaryText(entry.interval, {1, 1}), entry.iteration);
        }
    }
    if (count == 1) {
        return reject(*only, reason);
    }
    // A single balance in one group is a useful diagnostic location, not evidence that it caused the failure.
    const Occurrence joint{graph::noIndex, 0, {}, 0, 0, 0};
    return reject(groups.size() == 1 && balances == 1 ? *balance : joint,
                  "joint validation failed" + participants + " " + reason);
}
} // namespace derivean::engine::execution::detail
