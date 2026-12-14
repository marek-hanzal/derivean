#pragma once
#include "calculation-execution/fn/PlannedCalls.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "calculation-execution/schema/SpatialFieldProjectionFor.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include <concepts>
#include <expected>
#include <type_traits>
#include <utility>

namespace derivean::engine::execution {
namespace detail {
template <class Graph, std::size_t input, class Bindings, class Continuation> consteval bool readsSpatialSource() {
    constexpr auto field = Graph::plan.inputs[input].field;
    constexpr auto source =
        Graph::plan.fields[field].origin == graph::Origin::previous ? iterationFor<Graph, field>.initial : field;
    if constexpr (Graph::plan.fields[source].origin == graph::Origin::committed) {
        using Input = PlannedField<Graph, source>;
        return requires(const Bindings& bindings, const WorkingState<Continuation>& state,
                        const Occurrence& occurrence) {
            {
                bindings.read(std::type_identity<Input>{}, state, occurrence)
            } -> std::same_as<std::expected<Input, std::string>>;
        };
    }
    return true;
}

template <class Bindings, class Continuation, class Output>
concept AppliesSpatialOutput = requires(Bindings& bindings, const Output& output, const world::MatterView& base,
                                        WorkingState<Continuation>& state, ExecutionCounts& counts) {
    { bindings.apply(output, base, state, counts) } -> std::same_as<std::expected<void, std::string>>;
};

template <class Bindings, class Continuation, class Output>
consteval bool appliesSpatialOutputs(std::type_identity<Output>) {
    return AppliesSpatialOutput<Bindings, Continuation, Output>;
}

template <class Bindings, class Continuation, class... Outputs>
consteval bool appliesSpatialOutputs(std::type_identity<std::tuple<Outputs...>>) {
    return (AppliesSpatialOutput<Bindings, Continuation, Outputs> && ...);
}
} // namespace detail

template <class Graph, class Bindings, class Continuation>
concept SpatialFieldBindings =
    requires {
        sizeof(Graph);
        sizeof(Bindings);
        sizeof(Continuation);
        Graph::plan.nodes;
        requires std::same_as<typename Bindings::SpatialFieldProjection, SpatialFieldProjectionFor<Graph, Bindings>>;
    } &&
    requires(Bindings& bindings, const world::MatterView& base, const world::MatterView& candidate,
             world::MatterView& matter, const simulation::time::PhysicalInterval& interval,
             const std::vector<Activation>& roots, const detail::ExecutionGroup<Graph>& group,
             const WorkingState<Continuation>& before, const WorkingState<Continuation>& after, ExecutionCounts& counts,
             const ExecutionCounts& recordedCounts) {
        { std::as_const(bindings).validateFrame(interval, roots) } -> std::same_as<std::expected<void, std::string>>;
        { std::as_const(bindings).validateBase(base) } -> std::same_as<std::expected<void, std::string>>;
        { bindings.repair(group, base, matter, counts) } -> std::same_as<std::expected<bool, ExecutionFailure>>;
        { bindings.setPendingIntervals(std::size_t{}) } -> std::same_as<void>;
        { std::as_const(bindings).evaluationsRemaining(recordedCounts) } -> std::same_as<std::uint64_t>;
        { std::as_const(bindings).validate(before, after) } -> std::same_as<std::expected<void, std::string>>;
        {
            std::as_const(bindings).preparePublication(base, candidate, counts)
        } -> std::same_as<std::expected<world::MatterView, std::string>>;
    } &&
    []<std::size_t... inputs, std::size_t... nodes>(std::index_sequence<inputs...>, std::index_sequence<nodes...>) {
        return (detail::readsSpatialSource<Graph, inputs, Bindings, Continuation>() && ...) &&
               (detail::appliesSpatialOutputs<Bindings, Continuation>(
                    std::type_identity<typename decltype(detail::resultOf(
                        detail::Calculation<Graph, nodes>::calculate))::value_type>{}) &&
                ...);
    }(std::make_index_sequence<Graph::plan.inputs.size()>{}, std::make_index_sequence<Graph::plan.nodes.size()>{});
} // namespace derivean::engine::execution
