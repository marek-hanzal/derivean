#pragma once
#include "calculation-graph/fn/CompileGraph.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-graph/schema/RefinementParameters.hpp"
#include "refinement-graph/schema/RefinementPlan.hpp"
#include "refinement-graph/schema/RefinementSettlement.hpp"
#include <tuple>

namespace derivean::simulation::refinement {
using MatterInput =
    graph::Field<"refinementMatter", graph::Quantity::matterView, graph::Scope::region, graph::Origin::committed>;
using IntervalInput =
    graph::Field<"refinementInterval", graph::Quantity::context, graph::Scope::interval, graph::Origin::committed>;
using ParametersInput = graph::Field<"refinementParameters", graph::Quantity::refinementParameters,
                                     graph::Scope::interval, graph::Origin::committed>;

using PlanOutput = graph::Field<"selectedRefinements", graph::Quantity::refinementPlan, graph::Scope::interval>;
using TimeDecision = graph::Field<"refinementTimeDecision", graph::Quantity::decision, graph::Scope::interval>;
using FluxOutput =
    graph::Field<"proposedRefinementFluxes", graph::Quantity::refinementFluxBatch, graph::Scope::interval>;
using SettlementOutput =
    graph::Field<"settledRefinementFluxes", graph::Quantity::refinementSettlement, graph::Scope::interval>;

[[nodiscard]] std::tuple<PlanOutput, TimeDecision> planRefinement(const MatterInput& matter, const IntervalInput& frame,
                                                                  const ParametersInput& parameters);
[[nodiscard]] FluxOutput proposeRefinementFluxes(const MatterInput& matter, const IntervalInput& frame,
                                                 const ParametersInput& parameters);
[[nodiscard]] SettlementOutput settleRefinementFluxes(const MatterInput& matter, const IntervalInput& frame,
                                                      const ParametersInput& parameters, const PlanOutput& plan,
                                                      const FluxOutput& fluxes);

template <class... Entries>
using RefinementGraphWith =
    graph::Graph<graph::Source<MatterInput>, graph::Source<IntervalInput>, graph::Source<ParametersInput>,
                 graph::Node<"planRefinement", "localRefinement", planRefinement>,
                 graph::Node<"proposeRefinementFluxes", "localRefinement", proposeRefinementFluxes>,
                 graph::Node<"settleRefinementFluxes", "localRefinement", settleRefinementFluxes>, Entries...>;

struct RefinementGraph : RefinementGraphWith<> {};
} // namespace derivean::simulation::refinement
