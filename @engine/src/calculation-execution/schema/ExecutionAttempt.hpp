#pragma once
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "calculation-execution/schema/ExecutionLimits.hpp"
#include "calculation-execution/schema/WorkIndex.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include <concepts>
#include <unordered_map>

namespace derivean::simulation::refinement {
struct RefinementGraph;
}

namespace derivean::engine::refinement {
struct RefinementBindings;
}

namespace derivean::engine::execution {
// Open this path only for a graph and binding that together validate and publish full MatterViews.
template <class Graph, class Bindings>
inline constexpr bool hasSpatialFieldProjection = std::same_as<Graph, simulation::refinement::RefinementGraph> &&
                                                  std::same_as<Bindings, refinement::RefinementBindings>;

template <class Graph, class Time, class Continuation, class Bindings, bool initialization = false>
struct ExecutionAttempt {
    static constexpr bool initializing = initialization;
    // This graph reads and projects the complete affine inventory by MatterView.
    static constexpr bool preservesSpatialFields = !initialization && hasSpatialFieldProjection<Graph, Bindings>;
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
