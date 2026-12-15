#pragma once

#include "calculation-graph/schema/Declaration.hpp"
#include "calculation-graph/schema/Diagnostic.hpp"
#include "calculation-graph/schema/Plan.hpp"

#include <algorithm>
#include <type_traits>

namespace derivean::core::graph::detail {

constexpr std::uint32_t findField(const auto& plan, std::string_view name) {
    using FieldEntry = typename std::remove_cvref_t<decltype(plan.fields)>::value_type;
    const auto found = std::ranges::lower_bound(plan.fields, name, {}, &FieldEntry::name);
    return found == plan.fields.end() || found->name != name ? noIndex
                                                             : static_cast<std::uint32_t>(found - plan.fields.begin());
}

template <typename QuantityType>
constexpr Problem mismatch(const PlannedField<QuantityType>& actual, const PlannedField<QuantityType>& expected) {
    using Traits = QuantityTraits<QuantityType>;
    if (Traits::requiresInterval(actual.quantity, expected.quantity)) {
        return Problem::missingInterval;
    }
    if (actual.unit != expected.unit) {
        return Problem::incompatibleUnit;
    }
    if (actual.quantity != expected.quantity) {
        return Problem::incompatibleQuantity;
    }
    if (actual.shape != expected.shape) {
        return Problem::incompatibleShape;
    }
    if (actual.scope != expected.scope) {
        return Problem::incompatibleScope;
    }
    return Problem::none;
}

template <typename QuantityType>
constexpr Problem checkField(const auto& plan, std::uint32_t index, const PlannedField<QuantityType>& expected) {
    if (index == noIndex) {
        return Problem::missingInput;
    }
    const auto& actual = plan.fields[index];
    if (const auto reason = mismatch(actual, expected); reason != Problem::none) {
        return reason;
    }
    return actual.origin == expected.origin ? Problem::none : Problem::incompatibleOrigin;
}

template <typename QuantityType>
constexpr Problem checkStock(const auto& plan, std::uint32_t index, const PlannedField<QuantityType>& expected) {
    using Traits = QuantityTraits<QuantityType>;
    if (index == noIndex) {
        return Problem::missingStock;
    }
    if (!Traits::isStockQuantity(expected.quantity) ||
        (expected.origin != Origin::committed && expected.origin != Origin::intermediate)) {
        return Problem::invalidStock;
    }
    return checkField(plan, index, expected);
}

template <typename QuantityType>
constexpr Problem checkPort(const auto& plan, std::uint32_t index, const Port<QuantityType>& port) {
    using Traits = QuantityTraits<QuantityType>;
    if (const auto reason = checkField(plan, index, port.field); reason != Problem::none) {
        return reason;
    }
    if (Traits::isTransferShape(port.field.shape)) {
        const auto stock = plan.fields[index].stock;
        if (stock == noIndex || plan.fields[stock].name != port.stock.name) {
            return Problem::invalidStock;
        }
        return checkStock(plan, stock, port.stock);
    }
    return Problem::none;
}

constexpr bool visible(const auto& plan, std::uint32_t index, std::string_view subgraph) {
    const auto& field = plan.fields[index];
    return field.producer == noIndex || field.published || plan.nodes[field.producer].subgraph == subgraph;
}

template <typename QuantityType>
constexpr std::string_view producerName(const auto& plan, const PlannedField<QuantityType>& field) {
    return field.producer == noIndex ? std::string_view{} : plan.nodes[field.producer].name;
}

template <typename QuantityType>
constexpr Diagnostic registerFields(auto& plan, std::span<const Declaration<QuantityType>> declarations) {
    std::uint32_t node = 0;
    std::uint32_t index = 0;
    for (const auto& entry : declarations) {
        if (entry.kind == Kind::source || entry.kind == Kind::iteration) {
            const auto& field = entry.port.field;
            if (entry.kind == Kind::source && field.origin != Origin::committed) {
                return {Problem::invalidSource, {}, field.name};
            }
            if (entry.kind == Kind::iteration && field.origin != Origin::previous) {
                return {Problem::invalidIteration, {}, field.name};
            }
            plan.fields[index++] = field;
        }
        if (entry.kind != Kind::operation) {
            continue;
        }
        const auto name = entry.node.name;
        if (name.empty() || entry.node.subgraph.empty()) {
            return {Problem::emptyName, name, {}};
        }
        if (node > 0 && plan.nodes[node - 1].name == name) {
            return {Problem::duplicateNode, name, {}};
        }
        if (entry.outputs.empty()) {
            return {Problem::missingOutput, name, {}};
        }
        plan.nodes[node] = entry.node;
        for (const auto& output : entry.outputs) {
            const auto& field = output.field;
            if (entry.returnsReference || output.invalidAccess || field.origin == Origin::committed ||
                field.origin == Origin::previous) {
                return {Problem::unauthorizedWrite, name, field.name};
            }
            plan.fields[index] = field;
            plan.fields[index++].producer = node;
        }
        ++node;
    }
    std::ranges::sort(plan.fields, {}, [](const auto& field) {
        return std::pair{field.name, field.producer};
    });
    for (std::size_t position = 0; position < plan.fields.size(); ++position) {
        const auto& field = plan.fields[position];
        if (field.name.empty()) {
            return {Problem::emptyName, producerName(plan, field), field.name};
        }
        if (position > 0 && field.name == plan.fields[position - 1].name) {
            const auto& owner = field.producer == noIndex ? plan.fields[position - 1] : field;
            return {Problem::ambiguousSource, producerName(plan, owner), field.name};
        }
    }
    return {};
}

template <typename QuantityType>
constexpr Diagnostic connectOutputs(auto& plan, std::span<const Declaration<QuantityType>> declarations) {
    using Traits = QuantityTraits<QuantityType>;
    for (const auto& entry : declarations) {
        for (const auto& output : entry.outputs) {
            if (Traits::isTransferShape(output.field.shape)) {
                auto& field = plan.fields[findField(plan, output.field.name)];
                field.stock = findField(plan, output.stock.name);
                if (const auto reason = checkStock(plan, field.stock, output.stock); reason != Problem::none) {
                    return {reason, entry.node.name, field.name};
                }
            }
        }
        if (entry.kind == Kind::publication) {
            const auto index = findField(plan, entry.port.field.name);
            if (const auto reason = checkPort(plan, index, entry.port); reason != Problem::none) {
                return {reason, {}, entry.port.field.name};
            }
            auto& field = plan.fields[index];
            if (field.producer == noIndex || field.published) {
                return {Problem::invalidPublication, producerName(plan, field), field.name};
            }
            if (Traits::isUnboundCoordinate(field.quantity)) {
                return {Problem::missingInterval, producerName(plan, field), field.name};
            }
            field.published = true;
        }
    }
    return {};
}

template <typename QuantityType>
constexpr Diagnostic connectInputs(auto& plan, std::span<const Declaration<QuantityType>> declarations) {
    std::uint32_t node = 0;
    std::uint32_t input = 0;
    for (const auto& entry : declarations) {
        if (entry.kind != Kind::operation) {
            continue;
        }
        auto& consumer = plan.nodes[node];
        if (entry.balance) {
            const auto& stock = entry.port.field;
            consumer.stock = findField(plan, stock.name);
            if (const auto reason = checkStock(plan, consumer.stock, stock); reason != Problem::none) {
                return {reason, consumer.name, stock.name};
            }
        }
        const auto first = input;
        for (const auto& port : entry.inputs) {
            const auto name = port.field.name;
            const auto field = findField(plan, name);
            if (port.invalidAccess) {
                return {Problem::unauthorizedWrite, consumer.name, name};
            }
            if (const auto reason = checkPort(plan, field, port); reason != Problem::none) {
                return {reason, consumer.name, name};
            }
            if (!visible(plan, field, consumer.subgraph)) {
                return {Problem::privateOutput, consumer.name, name};
            }
            for (auto previous = first; previous < input; ++previous) {
                if (plan.inputs[previous].field == field) {
                    return {Problem::duplicateInput, consumer.name, name};
                }
            }
            plan.inputs[input++] = {node, field};
        }
        ++node;
    }
    return {};
}

} // namespace derivean::core::graph::detail
