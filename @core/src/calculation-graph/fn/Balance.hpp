#pragma once

#include "calculation-graph/fn/Connect.hpp"

namespace derivean::core::graph::detail {

// Only a stock's common balance may produce the settlement applied at a boundary.
constexpr Diagnostic checkSettlement(const auto& plan, std::uint32_t index) {
    using QuantityType = typename std::remove_cvref_t<decltype(plan)>::QuantityType;
    using Traits = QuantityTraits<QuantityType>;
    const auto& field = plan.fields[index];
    const auto owner = producerName(plan, field);
    if (field.producer == noIndex || plan.nodes[field.producer].stock == noIndex) {
        return {Problem::missingBalance, owner, field.name};
    }
    const auto& stock = plan.fields[plan.nodes[field.producer].stock];
    if (!Traits::supportsSettlement(stock.quantity)) {
        return {Problem::invalidStock, owner, stock.name};
    }
    if (stock.scope != field.scope) {
        return {Problem::incompatibleScope, owner, field.name};
    }
    if (field.origin != Origin::intermediate) {
        return {Problem::incompatibleOrigin, owner, field.name};
    }
    for (std::uint32_t earlier = 0; earlier < index; ++earlier) {
        const auto& output = plan.fields[earlier];
        if (output.producer == field.producer && Traits::isSettlementQuantity(output.quantity)) {
            return {Problem::duplicateBalance, owner, field.name};
        }
    }
    return {};
}

constexpr Diagnostic checkBalances(const auto& plan) {
    using QuantityType = typename std::remove_cvref_t<decltype(plan)>::QuantityType;
    using Traits = QuantityTraits<QuantityType>;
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
        if (Traits::isSettlementQuantity(field.quantity)) {
            if (const auto error = checkSettlement(plan, index)) {
                return error;
            }
        }
        if (Traits::requiresTransferShapeForProposal(field.quantity) && field.origin == Origin::proposal &&
            !Traits::isTransferShape(field.shape)) {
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

} // namespace derivean::core::graph::detail
