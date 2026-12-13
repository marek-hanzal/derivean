#pragma once
#include "calculation-graph/fn/Declarations.hpp"
#include "calculation-graph/schema/Declaration.hpp"
#include <algorithm>
#include <type_traits>

namespace derivean::simulation::graph::detail {
template <Name name, Quantity quantity, Scope scope, Origin origin>
consteval Port portOf(std::type_identity<Field<name, quantity, scope, origin>>) {
    constexpr auto measurement = measure<quantity>();
    return {{name.view(), measurement.unit, quantity, measurement.shape, scope, origin}};
}

template <Name name, typename Stock> consteval Port portOf(std::type_identity<Request<name, Stock>>) {
    constexpr auto stock = portOf(std::type_identity<Stock>{}).field;
    if constexpr (stock.quantity == Quantity::transferStocks) {
        return {{name.view(), stock.unit, Quantity::transferRequests, Shape::transfer, stock.scope, Origin::proposal},
                stock};
    }
    return {{name.view(), "kg", Quantity::requestedMass, Shape::transfer, stock.scope, Origin::proposal}, stock};
}

template <typename Type> consteval Port describePort() {
    if constexpr (std::is_void_v<Type>) {
        return {};
    } else {
        return portOf(std::type_identity<Type>{});
    }
}

template <typename Argument> consteval Port inputPort() {
    using Input = std::remove_cvref_t<Argument>;
    auto port = describePort<Input>();
    port.invalidAccess = !std::is_same_v<Argument, const Input&>;
    return port;
}

template <typename Result> consteval Port outputPort() {
    auto port = describePort<std::remove_cvref_t<Result>>();
    port.invalidAccess = std::is_reference_v<Result>;
    return port;
}

template <typename... Inputs> inline constexpr std::array<Port, sizeof...(Inputs)> inputPorts{inputPort<Inputs>()...};

template <typename... Outputs>
inline constexpr std::array<Port, sizeof...(Outputs)> outputPorts{outputPort<Outputs>()...};

consteval std::span<const Port> results(std::type_identity<void>) {
    return {};
}

template <typename Result> consteval std::span<const Port> results(std::type_identity<Result>) {
    return outputPorts<Result>;
}

template <typename... Outputs> consteval std::span<const Port> results(std::type_identity<std::tuple<Outputs...>>) {
    return outputPorts<Outputs...>;
}

template <Name name, Name subgraph, auto operation> consteval Declaration describe(Node<name, subgraph, operation>) {
    static_assert(operation != nullptr, "A graph node must bind a calculation");
    return []<typename Result, typename... Inputs>(Result (*)(Inputs...)) consteval {
        return Declaration{.kind = Kind::operation,
                           .returnsReference = std::is_reference_v<Result>,
                           .node = {name.view(), subgraph.view()},
                           .inputs = inputPorts<Inputs...>,
                           .outputs = results(std::type_identity<std::remove_cvref_t<Result>>{})};
    }(operation);
}

template <Name name, Name subgraph, auto operation, typename Stock>
consteval Declaration describe(Balance<name, subgraph, operation, Stock>) {
    auto entry = describe(Node<name, subgraph, operation>{});
    entry.balance = true;
    entry.port = describePort<Stock>();
    return entry;
}

template <typename Input> consteval Declaration describe(Source<Input>) {
    return {.kind = Kind::source, .port = describePort<Input>()};
}

template <typename Output> consteval Declaration describe(Publish<Output>) {
    return {.kind = Kind::publication, .port = describePort<Output>()};
}

template <typename Previous, typename Initial, typename Next>
consteval Declaration describe(Iteration<Previous, Initial, Next>) {
    return {.kind = Kind::iteration,
            .port = describePort<Previous>(),
            .initial = describePort<Initial>(),
            .next = describePort<Next>()};
}

template <typename Change, Name recipient> consteval Declaration describe(Wake<Change, recipient>) {
    return {.kind = Kind::wake, .port = describePort<Change>(), .recipient = recipient.view()};
}

template <typename... Entries> consteval auto declarationsFor() {
    std::array<Declaration, sizeof...(Entries)> declarations{describe(Entries{})...};
    std::ranges::sort(declarations, {}, [](const Declaration& declaration) {
        return std::tuple{declaration.kind, declaration.node.name, declaration.port.field.name, declaration.recipient};
    });
    return declarations;
}

consteval auto storageFor(auto const& declarations) {
    std::array<std::size_t, 5> counts{};
    for (const auto& entry : declarations) {
        counts[0] += entry.kind == Kind::operation;
        counts[1] += entry.outputs.size() + (entry.kind == Kind::source || entry.kind == Kind::iteration);
        counts[2] += entry.inputs.size();
        counts[3] += entry.kind == Kind::iteration;
        counts[4] += entry.kind == Kind::wake;
    }
    return counts;
}
} // namespace derivean::simulation::graph::detail
