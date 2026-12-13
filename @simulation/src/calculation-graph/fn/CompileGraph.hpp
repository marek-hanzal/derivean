#pragma once
#include "calculation-graph/fn/Balance.hpp"
#include "calculation-graph/fn/Boundaries.hpp"
#include "calculation-graph/fn/Describe.hpp"
#include "calculation-graph/fn/Order.hpp"
#include "calculation-graph/schema/Compilation.hpp"
#include "calculation-graph/schema/Connection.hpp"

namespace derivean::simulation::graph {
namespace detail {
constexpr Diagnostic connect(auto& plan, std::span<const Declaration> declarations) {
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
    constexpr auto declarations = declarationsFor<Entries...>();
    constexpr auto counts = storageFor(declarations);
    Compilation<Plan<counts[0], counts[1], counts[2], counts[3], counts[4]>> compilation;
    compilation.error = connect(compilation.plan, declarations);
    return compilation;
}

template <Name name, typename Entry> consteval bool matches() {
    if constexpr (requires { Entry::identifier; }) {
        return Entry::identifier == name.view();
    }
    return false;
}

template <Name name, typename First, typename... Rest> consteval auto calculation() {
    if constexpr (matches<name, First>()) {
        return First::calculate;
    } else if constexpr (sizeof...(Rest) > 0) {
        return calculation<name, Rest...>();
    } else {
        static_assert(matches<name, First>(), "Operation missing from this graph");
    }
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
    static constexpr auto plan = detail::compilation<Entries...>.plan;

    template <Name name, typename... Inputs> static constexpr auto evaluate(const Inputs&... inputs) {
        constexpr auto operation = detail::calculation<name, Entries...>();
        return operation(inputs...);
    }
};
} // namespace derivean::simulation::graph
