#pragma once
#include "calculation-graph/fn/Connect.hpp"

namespace derivean::simulation::graph::detail {
constexpr std::uint32_t dependency(const auto& plan, std::uint32_t field) {
    // At entry only the initial value is a dependency. The next result belongs to a later pass.
    for (const auto& iteration : plan.iterations) {
        if (field == iteration.previous) {
            return plan.fields[iteration.initial].producer;
        }
    }
    return plan.fields[field].producer;
}

template <std::size_t nodeCount> constexpr void reindex(auto& plan, const std::array<std::uint32_t, nodeCount>& order) {
    std::array<std::size_t, nodeCount + 1> begin{};
    for (const auto& input : plan.inputs) {
        ++begin[input.node + 1];
    }
    for (std::size_t index = 1; index < begin.size(); ++index) {
        begin[index] += begin[index - 1];
    }
    std::array<std::uint32_t, nodeCount> inverse{};
    const auto originalNodes = plan.nodes;
    const auto originalInputs = plan.inputs;
    std::size_t offset = 0;
    for (std::uint32_t index = 0; index < nodeCount; ++index) {
        const auto previous = order[index];
        inverse[previous] = index;
        plan.nodes[index] = originalNodes[previous];
        for (auto input = begin[previous]; input < begin[previous + 1]; ++input) {
            plan.inputs[offset++] = {index, originalInputs[input].field};
        }
    }
    for (auto& field : plan.fields) {
        if (field.producer != noIndex) {
            field.producer = inverse[field.producer];
        }
    }
}

// A residual consumer may simply be downstream of a cycle. Follow unsatisfied inputs to an actual repeated node.
template <std::size_t nodeCount>
constexpr Diagnostic cycle(const auto& plan, const std::array<std::uint32_t, nodeCount>& pending) {
    std::array<std::uint32_t, nodeCount> blockedBy{};
    blockedBy.fill(noIndex);
    for (const auto& input : plan.inputs) {
        const auto producer = dependency(plan, input.field);
        if (producer != noIndex && pending[producer] != 0 && blockedBy[input.node] == noIndex) {
            blockedBy[input.node] = input.field;
        }
    }
    std::array<bool, nodeCount> visited{};
    std::size_t node = 0;
    while (pending[node] == 0) {
        ++node;
    }
    while (!visited[node]) {
        visited[node] = true;
        node = dependency(plan, blockedBy[node]);
    }
    return {Problem::cycle, plan.nodes[node].name, plan.fields[blockedBy[node]].name};
}

// Kahn's algorithm (docs/credits.md). Link each producer's readers once, only during constant evaluation.
constexpr Diagnostic orderNodes(auto& plan) {
    constexpr auto count = std::tuple_size_v<decltype(plan.nodes)>;
    std::array<std::uint32_t, count> order{};
    std::array<std::uint32_t, count> pending{};
    std::array<std::uint32_t, count> firstReader{};
    std::array<std::uint32_t, std::tuple_size_v<decltype(plan.inputs)>> nextReader{};
    firstReader.fill(noIndex);
    for (std::uint32_t index = 0; index < plan.inputs.size(); ++index) {
        const auto& input = plan.inputs[index];
        const auto producer = dependency(plan, input.field);
        if (producer != noIndex) {
            ++pending[input.node];
            nextReader[index] = firstReader[producer];
            firstReader[producer] = index;
        }
    }
    std::size_t ready = 0;
    for (std::uint32_t index = 0; index < count; ++index) {
        if (pending[index] == 0) {
            order[ready++] = index;
        }
    }
    std::size_t begin = 0;
    for (std::uint32_t level = 0; begin < ready; ++level) {
        const auto end = ready;
        // Indices still follow declaration names. Only independent nodes compete for order.
        if (end - begin > 1) {
            std::sort(order.begin() + begin, order.begin() + end);
        }
        for (; begin < end; ++begin) {
            const auto producer = order[begin];
            plan.nodes[producer].level = level;
            for (auto input = firstReader[producer]; input != noIndex; input = nextReader[input]) {
                const auto reader = plan.inputs[input].node;
                if (--pending[reader] == 0) {
                    order[ready++] = reader;
                }
            }
        }
    }
    if (ready != count) {
        return cycle(plan, pending);
    }
    reindex(plan, order);
    return {};
}
} // namespace derivean::simulation::graph::detail
