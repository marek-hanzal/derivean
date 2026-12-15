#pragma once

#include "calculation-graph/fn/Declarations.hpp"
#include "calculation-graph/schema/Declaration.hpp"

#include <algorithm>
#include <type_traits>

namespace derivean::core::graph::detail {

template <typename Type> struct ExtractQuantityType {
    using TypeResult = void;
};

template <Name name, auto quantity, Scope scope, Origin origin>
struct ExtractQuantityType<Field<name, quantity, scope, origin>> {
    using TypeResult = decltype(quantity);
};

template <Name name, typename Stock> struct ExtractQuantityType<Request<name, Stock>> {
    using TypeResult = typename ExtractQuantityType<Stock>::TypeResult;
};

template <typename Input> struct ExtractQuantityType<Source<Input>> {
    using TypeResult = typename ExtractQuantityType<Input>::TypeResult;
};

template <typename Output> struct ExtractQuantityType<Publish<Output>> {
    using TypeResult = typename ExtractQuantityType<Output>::TypeResult;
};

template <typename Change, Name recipient> struct ExtractQuantityType<Wake<Change, recipient>> {
    using TypeResult = typename ExtractQuantityType<Change>::TypeResult;
};

template <typename... Types> struct FirstQuantityType {
    using TypeResult = void;
};

template <typename First, typename... Rest> struct FirstQuantityType<First, Rest...> {
    using Candidate = typename ExtractQuantityType<std::remove_cvref_t<First>>::TypeResult;
    using TypeResult =
        std::conditional_t<!std::is_void_v<Candidate>, Candidate, typename FirstQuantityType<Rest...>::TypeResult>;
};

template <typename Previous, typename Initial, typename Next>
struct ExtractQuantityType<Iteration<Previous, Initial, Next>> {
    using TypeResult = typename FirstQuantityType<Previous, Initial, Next>::TypeResult;
};

template <typename... Outputs> struct ExtractQuantityType<std::tuple<Outputs...>> {
    using TypeResult = typename FirstQuantityType<Outputs...>::TypeResult;
};

template <typename Signature> struct SignatureQuantityType {
    using TypeResult = void;
};

template <typename Result, typename... Inputs> struct SignatureQuantityType<Result (*)(Inputs...)> {
    using TypeResult = typename FirstQuantityType<Result, Inputs...>::TypeResult;
};

template <Name name, Name subgraph, auto operation> struct ExtractQuantityType<Node<name, subgraph, operation>> {
    using TypeResult = typename SignatureQuantityType<decltype(operation)>::TypeResult;
};

template <Name name, Name subgraph, auto operation, typename Stock>
struct ExtractQuantityType<Balance<name, subgraph, operation, Stock>> {
    using NodeQuantity = typename SignatureQuantityType<decltype(operation)>::TypeResult;
    using StockQuantity = typename ExtractQuantityType<Stock>::TypeResult;
    using TypeResult = std::conditional_t<!std::is_void_v<NodeQuantity>, NodeQuantity, StockQuantity>;
};

template <typename... Entries> struct GraphQuantityType {
    using Deduced = typename FirstQuantityType<Entries...>::TypeResult;
    using TypeResult = std::conditional_t<std::is_void_v<Deduced>, NoQuantity, Deduced>;
};

template <typename QuantityType, Name name, auto quantity, Scope scope, Origin origin>
consteval Port<QuantityType> portOf(std::type_identity<Field<name, quantity, scope, origin>>) {
    static_assert(std::is_same_v<decltype(quantity), QuantityType>,
                  "All fields in a calculation graph must share one quantity type");
    constexpr auto measurement = QuantityTraits<QuantityType>::template measure<quantity>();
    return {{name.view(), measurement.unit, quantity, measurement.shape, scope, origin}};
}

template <typename QuantityType, Name name, Name stockName, auto stockQuantity, Scope scope, Origin origin>
consteval Port<QuantityType> portOf(std::type_identity<Request<name, Field<stockName, stockQuantity, scope, origin>>>) {
    static_assert(std::is_same_v<decltype(stockQuantity), QuantityType>,
                  "All requests in a calculation graph must share the graph quantity type");
    using Traits = QuantityTraits<QuantityType>;
    using Binding = typename Traits::template RequestBinding<stockQuantity>;
    constexpr auto stock =
        portOf<QuantityType>(std::type_identity<Field<stockName, stockQuantity, scope, origin>>{}).field;
    constexpr std::string_view unit = Binding::inheritStockUnit ? stock.unit : Binding::unit;
    return {{name.view(), unit, Binding::quantity, Binding::shape, stock.scope, Origin::proposal}, stock};
}

template <typename QuantityType, typename Type> consteval Port<QuantityType> describePort() {
    if constexpr (std::is_void_v<Type>) {
        return {};
    } else {
        return portOf<QuantityType>(std::type_identity<Type>{});
    }
}

template <typename QuantityType, typename Argument> consteval Port<QuantityType> inputPort() {
    using Input = std::remove_cvref_t<Argument>;
    auto port = describePort<QuantityType, Input>();
    port.invalidAccess = !std::is_same_v<Argument, const Input&>;
    return port;
}

template <typename QuantityType, typename Result> consteval Port<QuantityType> outputPort() {
    auto port = describePort<QuantityType, std::remove_cvref_t<Result>>();
    port.invalidAccess = std::is_reference_v<Result>;
    return port;
}

template <typename QuantityType, typename... Inputs>
inline constexpr std::array<Port<QuantityType>, sizeof...(Inputs)> inputPorts{inputPort<QuantityType, Inputs>()...};

template <typename QuantityType, typename... Outputs>
inline constexpr std::array<Port<QuantityType>, sizeof...(Outputs)> outputPorts{outputPort<QuantityType, Outputs>()...};

template <typename QuantityType> consteval std::span<const Port<QuantityType>> results(std::type_identity<void>) {
    return {};
}

template <typename QuantityType, typename Result>
consteval std::span<const Port<QuantityType>> results(std::type_identity<Result>) {
    return outputPorts<QuantityType, Result>;
}

template <typename QuantityType, typename... Outputs>
consteval std::span<const Port<QuantityType>> results(std::type_identity<std::tuple<Outputs...>>) {
    return outputPorts<QuantityType, Outputs...>;
}

template <typename QuantityType, Name name, Name subgraph, auto operation>
consteval Declaration<QuantityType> describe(Node<name, subgraph, operation>) {
    static_assert(operation != nullptr, "A graph node must bind a calculation");
    return []<typename Result, typename... Inputs>(Result (*)(Inputs...)) consteval {
        return Declaration<QuantityType>{.kind = Kind::operation,
                                         .returnsReference = std::is_reference_v<Result>,
                                         .node = {name.view(), subgraph.view()},
                                         .inputs = inputPorts<QuantityType, Inputs...>,
                                         .outputs =
                                             results<QuantityType>(std::type_identity<std::remove_cvref_t<Result>>{})};
    }(operation);
}

template <typename QuantityType, Name name, Name subgraph, auto operation, typename Stock>
consteval Declaration<QuantityType> describe(Balance<name, subgraph, operation, Stock>) {
    auto entry = describe<QuantityType>(Node<name, subgraph, operation>{});
    entry.balance = true;
    entry.port = describePort<QuantityType, Stock>();
    return entry;
}

template <typename QuantityType, typename Input> consteval Declaration<QuantityType> describe(Source<Input>) {
    return {.kind = Kind::source, .port = describePort<QuantityType, Input>()};
}

template <typename QuantityType, typename Output> consteval Declaration<QuantityType> describe(Publish<Output>) {
    return {.kind = Kind::publication, .port = describePort<QuantityType, Output>()};
}

template <typename QuantityType, typename Previous, typename Initial, typename Next>
consteval Declaration<QuantityType> describe(Iteration<Previous, Initial, Next>) {
    return {.kind = Kind::iteration,
            .port = describePort<QuantityType, Previous>(),
            .initial = describePort<QuantityType, Initial>(),
            .next = describePort<QuantityType, Next>()};
}

template <typename QuantityType, typename Change, Name recipient>
consteval Declaration<QuantityType> describe(Wake<Change, recipient>) {
    return {.kind = Kind::wake, .port = describePort<QuantityType, Change>(), .recipient = recipient.view()};
}

template <typename QuantityType, typename... Entries> consteval auto declarationsFor() {
    std::array<Declaration<QuantityType>, sizeof...(Entries)> declarations{describe<QuantityType>(Entries{})...};
    std::ranges::sort(declarations, {}, [](const Declaration<QuantityType>& declaration) {
        return std::tuple{declaration.kind, declaration.node.name, declaration.port.field.name, declaration.recipient};
    });
    return declarations;
}

consteval auto storageFor(const auto& declarations) {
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

} // namespace derivean::core::graph::detail
