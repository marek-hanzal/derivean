#pragma once

#include "calculation-graph/fn/Balance.hpp"
#include "calculation-graph/fn/Boundaries.hpp"
#include "calculation-graph/fn/Describe.hpp"
#include "calculation-graph/fn/Order.hpp"
#include "calculation-graph/schema/Compilation.hpp"
#include "calculation-graph/schema/Connection.hpp"

namespace derivean::core::graph {

namespace detail {

template <typename QuantityType>
constexpr Diagnostic connect(auto& plan, std::span<const Declaration<QuantityType>> declarations) {
    if (auto error = registerFields(plan, declarations)) {
        return error;
    }
    if (auto error = connectOutputs(plan, declarations)) {
        return error;
    }
    if (auto error = connectInputs(plan, declarations)) {
        return error;
    }
    if (auto error = connectBoundaries(plan, declarations)) {
        return error;
    }
    if (auto error = checkBalances(plan)) {
        return error;
    }
    return orderNodes(plan);
}

template <typename... Entries> consteval auto compile() {
    using QuantityType = typename GraphQuantityType<Entries...>::TypeResult;
    constexpr auto declarations = declarationsFor<QuantityType, Entries...>();
    constexpr auto counts = storageFor(declarations);
    Compilation<Plan<QuantityType, counts[0], counts[1], counts[2], counts[3], counts[4]>> compilation;
    compilation.error = connect(compilation.plan, std::span<const Declaration<QuantityType>>{declarations});
    return compilation;
}

template <typename Entry> consteval std::string_view operationName() {
    if constexpr (requires { Entry::identifier; }) {
        return Entry::identifier;
    }
    return {};
}

template <typename... Entries> consteval std::size_t entryIndex(std::string_view name) {
    constexpr std::array<std::string_view, sizeof...(Entries)> names{operationName<Entries>()...};
    return static_cast<std::size_t>(std::ranges::find(names, name) - names.begin());
}

template <typename QuantityType, typename Operation> consteval auto outputIndices(const auto& plan) {
    constexpr auto ports = describe<QuantityType>(Operation{}).outputs;
    std::array<std::uint32_t, ports.size()> indices{};
    for (std::size_t index = 0; index < ports.size(); ++index) {
        indices[index] = findField(plan, ports[index].field.name);
    }
    return indices;
}

template <typename... Entries> inline constexpr auto compilation = compile<Entries...>();

} // namespace detail

template <typename... Entries> consteval Diagnostic diagnose() {
    return detail::compilation<Entries...>.error;
}

// Give the constraint a concrete type so compiler diagnostics retain the reason and both connection names.
template <typename... Entries>
using GraphCheck = detail::Connection<diagnose<Entries...>().reason,
                                      Name<diagnose<Entries...>().node.size() + 1>{diagnose<Entries...>().node},
                                      Name<diagnose<Entries...>().field.size() + 1>{diagnose<Entries...>().field}>;

template <typename... Entries>
concept validGraph = requires { typename GraphCheck<Entries...>::Accepted; };

template <typename... Entries>
    requires validGraph<Entries...>
struct Graph {
    using QuantityType = typename detail::GraphQuantityType<Entries...>::TypeResult;
    static constexpr auto plan = detail::compilation<Entries...>.plan;

    template <std::size_t index>
    using Operation =
        std::tuple_element_t<detail::entryIndex<Entries...>(plan.nodes.at(index).name), std::tuple<Entries...>>;

    template <std::size_t index>
    static constexpr auto outputFields = detail::outputIndices<QuantityType, Operation<index>>(plan);

    template <Name name, typename... Inputs> static constexpr auto evaluate(const Inputs&... inputs) {
        constexpr auto index = std::ranges::find(plan.nodes, name.view(), &PlannedNode::name) - plan.nodes.begin();
        static_assert(index < plan.nodes.size(), "Operation missing from this graph");
        return Operation<index>::calculate(inputs...);
    }
};

} // namespace derivean::core::graph
