#pragma once
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "interval/fn/Intervals.hpp"
#include <expected>

namespace derivean::engine::execution::detail {
using Evaluation = std::expected<void, ExecutionFailure>;

inline auto reject(const Occurrence& occurrence, std::string reason) {
    return std::unexpected(ExecutionFailure{occurrence, std::move(reason)});
}

template <class Graph>
Evaluation deliver(ExecutionGroup<Graph>& group, const Delivery& delivery, const auto& bindings,
                   ExecutionCounts& counts) {
    const auto& source = group.occurrences[delivery.source];
    bool first = true;
    for (std::size_t node = 0; node < group.size; ++node) {
        if (Graph::plan.nodes[node].subgraph != delivery.recipient) {
            continue;
        }
        auto& target = group.occurrences[node];
        if (!target.interval) {
            target = {static_cast<std::uint32_t>(node),
                      delivery.area,
                      source.interval,
                      source.group,
                      group.iteration,
                      group.generation};
        }
        if (target.area != delivery.area) {
            return reject(source, "wake area conflicts with recipient binding");
        }
        const auto transferred = interval::transferPosition(delivery.position, target.interval);
        if (!transferred) {
            return reject(target, "wake outside receiving interval or unrepresentable");
        }
        group.active[node] = true;
        target.arrivals.push_back(*transferred);
        std::ranges::stable_sort(target.arrivals, [](const auto& left, const auto& right) {
            return left.coordinate < right.coordinate;
        });
        if (first) {
            ++counts.wakes;
            if constexpr (requires { bindings.woke(source, target, *transferred); }) {
                bindings.woke(source, target, *transferred);
            }
            first = false;
        }
    }
    return {};
}

template <class Graph>
Evaluation routeChanges(ExecutionGroup<Graph>& group, const auto& bindings, ExecutionCounts& counts) {
    std::ranges::stable_sort(group.outgoing, [](const auto& left, const auto& right) {
        return left.identity < right.identity;
    });
    for (auto& delivery : group.outgoing) {
        const auto known = std::ranges::find(group.incoming, delivery);
        if (known != group.incoming.end()) {
            delivery.feedback = known->feedback;
            continue;
        }
        // A recipient already evaluated in this pass cannot observe a late wake retroactively.
        // Re-run the same interval from its unchanged start, sharing the loop's iteration budget.
        bool late = false;
        for (std::size_t node = 0; node < group.size; ++node) {
            if (group.complete[node] && Graph::plan.nodes[node].subgraph == delivery.recipient) {
                late = true;
                break;
            }
        }
        if (late) {
            delivery.feedback = true;
            group.repeat = delivery.source;
            continue;
        }
        if (auto result = deliver(group, delivery, bindings, counts); !result) {
            return result;
        }
        group.incoming.push_back(delivery);
    }
    return {};
}

template <class Graph>
Evaluation emitChange(ExecutionGroup<Graph>& group, const Occurrence& source, std::uint32_t field,
                      const graph::ChangeLocation& change) {
    for (const auto& route : Graph::plan.wakes) {
        if (route.change != field) {
            continue;
        }
        const auto identity = interval::positionIdentity(change.position);
        if (!identity || !interval::transferPosition(change.position, source.interval)) {
            return reject(source, "invalid change position in source interval");
        }
        Delivery delivery{source.node, field, route.recipient, change.area, change.position, *identity};
        if (std::ranges::find(group.previousChanges, delivery) == group.previousChanges.end() &&
            std::ranges::find(group.outgoing, delivery) == group.outgoing.end()) {
            group.outgoing.push_back(std::move(delivery));
        }
    }
    return {};
}

template <class Graph>
Evaluation startPass(ExecutionGroup<Graph>& group, const auto& bindings, ExecutionCounts& counts) {
    group.complete.fill(false);
    group.active.fill(false);
    group.occurrences.fill({});
    group.results = {};
    group.outgoing.clear();
    group.closing.clear();
    group.cut.reset();
    group.repeat.reset();
    ++group.generation;
    for (const auto& root : group.roots) {
        bool selected = false;
        for (std::size_t node = 0; node < group.size; ++node) {
            if (!root.subgraph.empty() && Graph::plan.nodes[node].subgraph != root.subgraph) {
                continue;
            }
            auto& target = group.occurrences[node];
            if (target.interval) {
                return reject(target, "duplicate subgraph activation in a group");
            }
            target = {static_cast<std::uint32_t>(node),
                      root.area,
                      root.interval,
                      root.group,
                      group.iteration,
                      group.generation};
            group.active[node] = !root.sleeping;
            selected = true;
        }
        if (!selected) {
            return reject({graph::noIndex, root.area, root.interval, root.group, group.iteration, group.generation},
                          "unknown subgraph");
        }
    }
    for (const auto& delivery : group.incoming) {
        if (auto result = deliver(group, delivery, bindings, counts); !result) {
            return result;
        }
    }
    return {};
}
} // namespace derivean::engine::execution::detail
