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
    std::array<std::uint32_t, nodeCount> inverse{};
    const auto originalNodes = plan.nodes;
    const auto originalInputs = plan.inputs;
    std::size_t offset = 0;
    for (std::uint32_t index = 0; index < nodeCount; ++index) {
        const auto previous = order[index];
        inverse[previous] = index;
        plan.nodes[index] = originalNodes[previous];
        for (const auto& input : originalInputs) {
            if (input.node == previous) {
                plan.inputs[offset++] = {index, input.field};
            }
        }
    }
    for (auto& field : plan.fields) {
        if (field.producer != noIndex) {
            field.producer = inverse[field.producer];
        }
    }
}

// Kahn's algorithm (docs/credits.md), emitting the complete ready set in name order at each level.
constexpr Diagnostic orderNodes(auto& plan) {
    constexpr auto count = std::tuple_size_v<decltype(plan.nodes)>;
    std::array<std::uint32_t, count> order{};
    std::array<std::uint32_t, count> pending{};
    std::size_t scheduled = 0;
    for (const auto& input : plan.inputs) {
        if (dependency(plan, input.field) != noIndex) {
            ++pending[input.node];
        }
    }
    for (std::uint32_t level = 0; scheduled < count; ++level) {
        const auto begin = scheduled;
        for (std::uint32_t index = 0; index < count; ++index) {
            if (pending[index] == 0) {
                pending[index] = noIndex;
                plan.nodes[index].level = level;
                order[scheduled++] = index;
            }
        }
        if (begin == scheduled) {
            for (const auto& input : plan.inputs) {
                const auto producer = dependency(plan, input.field);
                if (producer != noIndex && pending[producer] != noIndex) {
                    return {Problem::cycle, plan.nodes[input.node].name, plan.fields[input.field].name};
                }
            }
        }
        for (const auto& input : plan.inputs) {
            const auto producer = dependency(plan, input.field);
            if (producer != noIndex && pending[producer] == noIndex && plan.nodes[producer].level == level) {
                --pending[input.node];
            }
        }
    }
    reindex(plan, order);
    return {};
}
} // namespace derivean::simulation::graph::detail
