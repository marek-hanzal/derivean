#pragma once
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "interval/fn/Intervals.hpp"
#include "refinement-execution/fn/RepairRefinement.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <memory>
#include <utility>
#include <vector>

namespace derivean::engine::refinement {
template <class Graph = physical::RefinementGraph, class Bindings = RefinementBindings, class Continuation,
          class... BindingInputs>
[[nodiscard]] auto beginRefinementSample(
    execution::SampleStore<simulation::time::SampleTime, Continuation>& store,
    const typename execution::SampleStore<simulation::time::SampleTime, Continuation>::View& base,
    const simulation::time::PreparedSample& prepared, const simulation::interval::Interval& root,
    physical::RefinementInputs inputs, RefinementLimits limits = {}, execution::ExecutionLimits executionLimits = {},
    BindingInputs&&... bindingInputs) {
    auto parameters = std::make_shared<const physical::RefinementParameters>(physical::RefinementParameters{
        std::make_shared<const physical::RefinementInputs>(std::move(inputs)), root, prepared.physical, limits.budget,
        limits.maximumRequestsPerInterval, limits.maximumFluxesPerInterval});
    return execution::beginSample<Graph>(
        store, base, prepared, Bindings{std::move(parameters), limits, std::forward<BindingInputs>(bindingInputs)...},
        std::vector<execution::Activation>{{1, "", 0, root}}, executionLimits);
}
} // namespace derivean::engine::refinement
