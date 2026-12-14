#pragma once
#include "calculation-graph/fn/CompileGraph.hpp"
#include "calculation-graph/schema/CalculationDecision.hpp"
#include "hydrostatic/fn/Radial.hpp"

namespace derivean::simulation::hydrostatic::binding {
template <graph::Name name, graph::Origin origin>
using Estimate = graph::Field<name, graph::Quantity::radialIteration, graph::Scope::region, origin>;

using Initial = Estimate<"initialEstimate", graph::Origin::committed>;
using Previous = Estimate<"previousEstimate", graph::Origin::previous>;
using Next = Estimate<"nextEstimate", graph::Origin::intermediate>;
using Convergence = graph::Field<"hydrostaticConvergence", graph::Quantity::decision, graph::Scope::interval>;

[[nodiscard]] std::expected<Initial, std::string> initialize(RadialInput input);
[[nodiscard]] std::tuple<Next, Convergence> iterate(const Previous& previous);

using InitializationGraph = graph::Graph<graph::Source<Initial>, graph::Node<"iterateRadial", "hydrostatic", iterate>,
                                         graph::Iteration<Previous, Initial, Next>>;
} // namespace derivean::simulation::hydrostatic::binding
