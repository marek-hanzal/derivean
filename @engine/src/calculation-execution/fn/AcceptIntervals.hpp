#pragma once
#include "calculation-execution/fn/RefineInterval.hpp"
#include "calculation-execution/fn/RejectValidation.hpp"
#include "matter/fn/CommitMatter.hpp"
#include <algorithm>
#include <format>
#include <type_traits>

namespace derivean::engine::execution::detail {
// Activation survives the accepted boundary. Trial wakes never touch a later interval.
template <class Graph> void continueActive(const ExecutionGroup<Graph>& group, std::vector<Activation>& next) {
    for (std::size_t node = 0; node < group.size; ++node) {
        if (!group.active[node]) {
            continue;
        }
        const auto subgraph = Graph::plan.nodes[node].subgraph;
        auto found = std::ranges::find_if(next, [&](const auto& root) {
            return root.subgraph.empty() || root.subgraph == subgraph;
        });
        if (found != next.end()) {
            found->sleeping = false;
        } else {
            const auto& occurrence = group.occurrences[node];
            next.push_back(
                {occurrence.group, std::string(subgraph), occurrence.area, next.at(group.frameOwners[node]).interval});
        }
    }
}

template <class Graph> Evaluation project(const ExecutionGroup<Graph>& group, auto& attempt, auto& candidate) {
    auto& current = attempt.current;
    const auto& bindings = attempt.bindings;
    Evaluation outcome;
    for (std::size_t node = 0; node < group.size; ++node) {
        if (!group.complete[node]) {
            continue;
        }
        current = group.occurrences[node];
        if (!claimArea(attempt.areaOwners, current.area, current.group)) {
            return reject(current, "a wake crossed independent groups");
        }
        dispatch<Graph>(node, [&]<std::size_t index>() {
            visitOutputs<Graph, index>(group.results, [&](std::uint32_t, const auto& output) {
                if constexpr (std::same_as<decltype(output.value), simulation::transfer::TransferSettlement>) {
                    if (outcome) {
                        outcome = claimTransfers(attempt.areaOwners, current, output.value);
                    }
                }
                if (outcome) {
                    const auto applied = [&] {
                        if constexpr (std::remove_reference_t<decltype(attempt)>::preservesSpatialFields) {
                            return attempt.bindings.apply(output, (**attempt.lease).matter, candidate, attempt.counts);
                        } else {
                            return bindings.apply(output, candidate, current);
                        }
                    }();
                    if (!applied) {
                        outcome = reject(current, applied.error());
                    }
                }
            });
        });
        if (!outcome) {
            return outcome;
        }
    }
    return outcome;
}

template <typename Attempt> Evaluation acceptIntervals(Attempt& attempt) {
    auto candidate = *attempt.working;
    for (auto& group : attempt.groups) {
        if (auto applied = project(group, attempt, candidate); !applied) {
            return applied;
        }
    }
    if constexpr (!Attempt::preservesSpatialFields) {
        const auto varying = std::ranges::find_if(candidate.points, [](const auto& point) {
            return !point.fieldGradients.empty();
        });
        if (varying != candidate.points.end()) {
            return rejectValidation(attempt.groups,
                                    std::format("S03 projection contains unsupported spatial gradients at point {}",
                                                varying - candidate.points.begin()));
        }
    }
    if (auto valid =
            std::as_const(attempt.bindings).validate(std::as_const(*attempt.working), std::as_const(candidate));
        !valid) {
        return rejectValidation(attempt.groups, valid.error());
    }
    attempt.working = std::move(candidate);
    attempt.counts.acceptedIntervals += attempt.groups.size();
    std::erase_if(attempt.groups, [](const auto& group) {
        return group.pending.empty();
    });
    for (auto& group : attempt.groups) {
        auto next = std::move(group.pending.back());
        group.pending.pop_back();
        continueActive(group, next);
        group.roots = std::move(next);
        group.closed = std::move(group.closing);
        group.previousChanges = std::move(group.outgoing);
        resetInterval(group);
        if (auto result = startPass(group, attempt.bindings, attempt.counts); !result) {
            return result;
        }
    }
    return {};
}

template <class Attempt> Evaluation publish(Attempt& attempt) {
    const auto& base = *attempt.lease;
    auto matter = base ? base->matter : world::MatterView{};
    if constexpr (Attempt::preservesSpatialFields) {
        auto candidate =
            std::as_const(attempt.bindings)
                .preparePublication(std::as_const(matter), std::as_const(attempt.working->matter), attempt.counts);
        if (!candidate) {
            return reject(attempt.current, candidate.error());
        }
        matter = std::move(*candidate);
    } else {
        world::SpatialLayout layout;
        if constexpr (Attempt::initializing) {
            layout = attempt.bindings.initialLayout();
        } else {
            layout = matter->layout;
        }
        if (auto result = simulation::commitMatter(matter, attempt.working->points, layout); !result) {
            return reject(attempt.current, result.error());
        }
        if constexpr (Attempt::initializing) {
            // Check the exact S01 object the reader will acquire, including its index and component ordering.
            if (auto valid = attempt.bindings.validateInitialMatter(std::as_const(matter)); !valid) {
                return reject(attempt.current, valid.error());
            }
        }
    }
    attempt.published = attempt.store.publish(
        attempt.lease, {std::move(matter), std::move(attempt.targetTime), std::move(attempt.working->continuation)});
    if (!attempt.published) {
        return reject(attempt.current, "superseded sample or session");
    }
    return {};
}
} // namespace derivean::engine::execution::detail
