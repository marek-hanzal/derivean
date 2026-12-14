#pragma once
#include "calculation-execution/fn/SpatialFieldBindings.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "calculation-execution/schema/ExecutionLimits.hpp"
#include "calculation-execution/schema/WorkIndex.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include <unordered_map>

namespace derivean::engine::execution {
template <class Graph, class Time, class Continuation, class Bindings, bool initialization = false>
struct ExecutionAttempt {
    static constexpr bool initializing = initialization;
    static constexpr bool preservesSpatialFields =
        !initialization && SpatialFieldBindings<Graph, Bindings, Continuation>;
    using Plan = Graph;
    SampleStore<Time, Continuation>& store;
    typename SampleStore<Time, Continuation>::Lease lease;
    Time targetTime;
    Bindings bindings;
    std::vector<Activation> roots;
    ExecutionLimits limits;
    ExecutionCounts counts{};
    typename SampleStore<Time, Continuation>::View published{};
    std::optional<ExecutionFailure> invalid{};
    std::optional<WorkingState<Continuation>> working{};
    std::vector<detail::ExecutionGroup<Graph>> groups{};
    std::vector<detail::WorkIndex> work{};
    std::unordered_map<std::uint64_t, std::uint64_t> areaOwners{};
    std::size_t next = 0;
    Occurrence current{simulation::graph::noIndex, 0, {}, 0, 0, 0};
};
} // namespace derivean::engine::execution
