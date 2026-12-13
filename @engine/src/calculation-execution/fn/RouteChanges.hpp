#pragma once
#include "calculation-execution/fn/EvaluateNode.hpp"
#include "calculation-execution/fn/InvalidateFeedback.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "interval/fn/Intervals.hpp"
#include <expected>
#include <ranges>

namespace derivean::engine::execution::detail {
using Evaluation = std::expected<void, ExecutionFailure>;

inline auto reject(const Occurrence& occurrence, std::string reason) {
    return std::unexpected(ExecutionFailure{occurrence, std::move(reason)});
}

inline std::expected<interval::IntervalPosition, ExecutionFailure> receivingPosition(const Delivery& delivery,
                                                                                     const Occurrence& source,
                                                                                     const Occurrence& target) {
    if (target.area != delivery.area) {
        return reject(source, "wake area conflicts with recipient binding");
    }
    const auto transferred = interval::transferPosition(delivery.position, target.interval);
    if (!transferred) {
        return reject(target, "wake outside receiving interval or unrepresentable");
    }
    return *transferred;
}

template <class Graph>
Evaluation deliver(ExecutionGroup<Graph>& group, const Delivery& delivery, const Occurrence& source,
                   const auto& bindings, ExecutionCounts& counts) {
    bool first = true;
    for (std::size_t node = 0; node < group.size; ++node) {
        if (Graph::plan.nodes[node].subgraph != delivery.recipient) {
            continue;
        }
        auto& target = group.occurrences[node];
        if (!target.interval) {
            group.frameOwners[node] = group.frameOwners[source.node];
            target = {static_cast<std::uint32_t>(node),
                      delivery.area,
                      source.interval,
                      source.group,
                      group.iteration,
                      group.generation};
        }
        const auto transferred = receivingPosition(delivery, source, target);
        if (!transferred) {
            return std::unexpected(transferred.error());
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
std::optional<std::size_t> activeRecipient(const ExecutionGroup<Graph>& group, const Delivery& delivery) {
    for (std::size_t node = 0; node < group.size; ++node) {
        if (group.active[node] && group.occurrences[node].area == delivery.area &&
            Graph::plan.nodes[node].subgraph == delivery.recipient) {
            return node;
        }
    }
    return {};
}

// Freeze the direct inputs immediately before the recipient first runs. A later arrival then
// follows the ordinary back-edge path. Until a node is ready, more forward inputs can still arrive.
template <class Graph> bool canReplay(const ExecutionGroup<Graph>& group, const Delivery& delivery) {
    bool runnable = false;
    for (std::size_t node = 0; node < group.size; ++node) {
        if (Graph::plan.nodes[node].subgraph != delivery.recipient) {
            continue;
        }
        const auto& target = group.occurrences[node];
        if (group.complete[node] || !group.active[node] || target.area != delivery.area ||
            target.interval != group.feedbackSources[node].interval) {
            return false;
        }
        runnable |= ready(group, node);
    }
    const auto forward = [&](const Delivery& input) {
        return !input.feedback && input.recipient == delivery.recipient && input.area == delivery.area;
    };
    if (!runnable) {
        return false;
    }
    const bool unchanged = std::ranges::is_permutation(group.previousDeliveries | std::views::filter(forward),
                                                       group.incoming | std::views::filter(forward));
    // A changed forward set invalidates the receiver's own reaction. An independent late
    // cause still has to be replayed and checked against its sender at the end of the pass.
    return unchanged || !dependents(group, delivery.recipient)[delivery.source];
}

// A changed or withdrawn cause invalidates the old reaction, even if another cause reached the
// same recipient. Fresh calculations can emit an earlier, later or identical reaction again.
template <class Graph>
Evaluation deliverFeedback(ExecutionGroup<Graph>& group, const auto& bindings, ExecutionCounts& counts) {
    for (const auto& delivery : group.previousDeliveries) {
        if (!delivery.feedback || std::ranges::find(group.incoming, delivery) != group.incoming.end()) {
            continue;
        }
        if (canReplay(group, delivery)) {
            if (auto result = deliver(group, delivery, group.feedbackSources.at(delivery.source), bindings, counts);
                !result) {
                return result;
            }
            group.incoming.push_back(delivery);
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
                // Validate before deferring, even if this is the last pass or the sender later withdraws.
                if (auto position =
                        receivingPosition(delivery, group.occurrences[delivery.source], group.occurrences[node]);
                    !position) {
                    return std::unexpected(position.error());
                }
                late = true;
                break;
            }
        }
        if (late) {
            delivery.feedback = true;
            group.repeat = delivery.source;
            continue;
        }
        if (auto result = deliver(group, delivery, group.occurrences[delivery.source], bindings, counts); !result) {
            return result;
        }
        group.incoming.push_back(delivery);
    }
    return deliverFeedback(group, bindings, counts);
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
        Delivery delivery{source.node, source.area, field, route.recipient, change.area, change.position, *identity};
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
    group.incoming.clear();
    group.closing.clear();
    group.cut.reset();
    group.repeat.reset();
    ++group.generation;
    for (std::size_t index = 0; index < group.roots.size(); ++index) {
        const auto& root = group.roots[index];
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
            if (group.generation == 1) {
                group.frameOwners[node] = index;
            }
            group.active[node] = !root.sleeping;
            selected = true;
        }
        if (!selected) {
            return reject({graph::noIndex, root.area, root.interval, root.group, group.iteration, group.generation},
                          "unknown subgraph");
        }
    }
    return deliverFeedback(group, bindings, counts);
}
} // namespace derivean::engine::execution::detail
