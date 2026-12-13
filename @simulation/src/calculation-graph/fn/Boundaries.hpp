#pragma once
#include "calculation-graph/fn/Connect.hpp"

namespace derivean::simulation::graph::detail {
constexpr Diagnostic connectIteration(auto& plan, const Declaration& entry, std::uint32_t slot) {
    const auto& previous = entry.port.field;
    const auto index = findField(plan, previous.name);
    const auto first = std::ranges::find(plan.inputs, index, &PlannedInput::field);
    if (first == plan.inputs.end()) {
        return {Problem::invalidIteration, {}, previous.name};
    }
    const auto reader = plan.nodes[first->node].name;
    const auto initial = findField(plan, entry.initial.field.name);
    const auto next = findField(plan, entry.next.field.name);
    if (initial == noIndex) {
        return {Problem::missingInitial, reader, previous.name};
    }
    if (const auto reason = checkPort(plan, initial, entry.initial); reason != Problem::none) {
        return {reason, reader, entry.initial.field.name};
    }
    if (const auto reason = checkPort(plan, next, entry.next); reason != Problem::none) {
        return {reason, reader, entry.next.field.name};
    }
    if (initial == next || plan.fields[next].origin != Origin::intermediate ||
        (plan.fields[initial].origin != Origin::committed && plan.fields[initial].origin != Origin::intermediate)) {
        return {Problem::invalidIteration, reader, previous.name};
    }
    for (const auto field : {initial, next}) {
        if (const auto reason = mismatch(plan.fields[field], previous); reason != Problem::none) {
            return {reason, reader, plan.fields[field].name};
        }
        for (const auto& input : plan.inputs) {
            if (input.field == index && !visible(plan, field, plan.nodes[input.node].subgraph)) {
                return {Problem::privateOutput, plan.nodes[input.node].name, plan.fields[field].name};
            }
        }
    }
    plan.iterations[slot] = {index, initial, next};
    return {};
}

constexpr Diagnostic connectWake(auto& plan, const Declaration& entry, std::uint32_t slot) {
    const auto name = entry.port.field.name;
    const auto change = findField(plan, name);
    if (change == noIndex) {
        return {Problem::missingInput, entry.recipient, name};
    }
    const auto& field = plan.fields[change];
    const auto producer = producerName(plan, field);
    if (const auto reason = checkPort(plan, change, entry.port); reason != Problem::none) {
        return {reason, producer, name};
    }
    if (field.quantity == Quantity::localCoordinate) {
        return {Problem::missingInterval, producer, name};
    }
    if ((field.quantity != Quantity::change && field.quantity != Quantity::changes) || field.scope != Scope::region ||
        field.producer == noIndex ||
        std::ranges::find(plan.nodes, entry.recipient, &PlannedNode::subgraph) == plan.nodes.end()) {
        return {Problem::invalidWake, producer, name};
    }
    if (!visible(plan, change, entry.recipient)) {
        return {Problem::privateOutput, producer, name};
    }
    const PlannedWake wake{change, entry.recipient};
    if (slot != 0 && plan.wakes[slot - 1] == wake) {
        return {Problem::duplicateWake, producer, name};
    }
    plan.wakes[slot] = wake;
    return {};
}

constexpr Diagnostic connectBoundaries(auto& plan, std::span<const Declaration> declarations) {
    std::uint32_t iteration = 0;
    std::uint32_t wake = 0;
    for (const auto& entry : declarations) {
        if (entry.kind == Kind::iteration) {
            if (auto error = connectIteration(plan, entry, iteration++)) {
                return error;
            }
        } else if (entry.kind == Kind::wake) {
            if (auto error = connectWake(plan, entry, wake++)) {
                return error;
            }
        }
    }
    return {};
}
} // namespace derivean::simulation::graph::detail
