#pragma once
#include "calculation-graph/fn/Connect.hpp"

namespace derivean::simulation::graph::detail {
constexpr Diagnostic checkBalances(const auto& plan) {
    for (std::uint32_t index = 0; index < plan.nodes.size(); ++index) {
        const auto& node = plan.nodes[index];
        if (node.stock == noIndex) {
            continue;
        }
        const auto stock = plan.fields[node.stock].name;
        for (std::uint32_t earlier = 0; earlier < index; ++earlier) {
            if (plan.nodes[earlier].stock == node.stock) {
                return {Problem::duplicateBalance, node.name, stock};
            }
        }
        bool hasStock = false;
        bool hasContributions = false;
        for (const auto& input : plan.inputs) {
            if (input.node == index) {
                hasStock |= input.field == node.stock;
                hasContributions |= plan.fields[input.field].stock == node.stock;
            }
        }
        if (!hasStock) {
            return {Problem::missingStock, node.name, stock};
        }
        if (!hasContributions) {
            return {Problem::invalidContribution, node.name, stock};
        }
    }
    // A transfer can only enter its stock's single balance. Duplicate inputs were rejected at connection.
    for (std::uint32_t index = 0; index < plan.fields.size(); ++index) {
        const auto& field = plan.fields[index];
        if (field.quantity == Quantity::requestedMass && field.origin == Origin::proposal &&
            field.shape != Shape::transfer) {
            return {Problem::invalidContribution, producerName(plan, field), field.name};
        }
        if (field.stock == noIndex) {
            continue;
        }
        // The request can name a stock without reading it. Check after all publications have been resolved.
        if (field.producer != noIndex && !visible(plan, field.stock, plan.nodes[field.producer].subgraph)) {
            return {Problem::privateOutput, producerName(plan, field), plan.fields[field.stock].name};
        }
        bool consumed = false;
        for (const auto& input : plan.inputs) {
            if (input.field == index) {
                const auto& node = plan.nodes[input.node];
                if (field.stock != node.stock) {
                    return {Problem::invalidContribution, node.name, field.name};
                }
                consumed = true;
            }
        }
        if (!consumed) {
            return {Problem::missingBalance, producerName(plan, field), field.name};
        }
    }
    return {};
}
} // namespace derivean::simulation::graph::detail
