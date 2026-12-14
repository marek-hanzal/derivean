#pragma once
#include "calculation-execution/fn/PlannedCalls.hpp"
#include "calculation-execution/fn/RouteChanges.hpp"
#include "refinement-execution/schema/RefinementBindings.hpp"

namespace derivean::engine::refinement {
template <class Graph>
std::expected<bool, execution::ExecutionFailure> RefinementBindings::repair(
    const execution::detail::ExecutionGroup<Graph>& group, const world::MatterView& base, world::MatterView& matter,
    execution::ExecutionCounts& counts, std::vector<world::MatterPartitionChange>* changes) {
    constexpr auto planField = simulation::graph::detail::findField(Graph::plan, "selectedRefinements");
    constexpr auto settlementField = simulation::graph::detail::findField(Graph::plan, "settledRefinementFluxes");
    constexpr auto fluxField = simulation::graph::detail::findField(Graph::plan, "proposedRefinementFluxes");
    constexpr auto planner = Graph::plan.fields[planField].producer;
    constexpr auto fluxProducer = Graph::plan.fields[fluxField].producer;
    constexpr auto settlement = Graph::plan.fields[settlementField].producer;
    if (!group.complete[planner] || !group.complete[fluxProducer] || group.complete[settlement]) {
        return false;
    }
    const auto& output = execution::detail::outputAt<planField>(group.results);
    if (!output.value) {
        return execution::detail::reject(group.occurrences[planner], output.value.error());
    }
    const auto& flux = execution::detail::outputAt<fluxField>(group.results);
    const auto* cut = group.cut ? &group.cut->position : nullptr;
    auto repaired =
        repairPlan(**output.value, flux.value ? flux.value->get() : nullptr, cut, base, matter, counts, changes);
    if (!repaired) {
        return execution::detail::reject(group.occurrences[planner], repaired.error());
    }
    return *repaired;
}

} // namespace derivean::engine::refinement
