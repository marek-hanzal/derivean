#pragma once
#include "calculation-graph/fn/CompileGraph.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "gravity-graph/fn/GravityGraph.hpp"

namespace derivean::engine::planetRun::binding {
namespace graph = simulation::graph;
using Interval =
    graph::Field<"sampleInterval", graph::Quantity::context, graph::Scope::interval, graph::Origin::committed>;
using Inventory =
    graph::Field<"matter", graph::Quantity::materialFields, graph::Scope::region, graph::Origin::committed>;
using Gravity = graph::Field<"gravity", graph::Quantity::gravityField, graph::Scope::region, graph::Origin::committed>;
using Decision = graph::Field<"retainedInventory", graph::Quantity::decision, graph::Scope::interval>;

// Until a law produces a transfer, all sources must belong to the same unchanged inventory.
inline Decision retainInventory(const Interval& interval, const Inventory& inventory, const Gravity& gravity) {
    if (interval.value.physicalInterval.durationSeconds <= 0) {
        return {{graph::CalculationAction::reject, {}, "Nonpositive planet interval"}};
    }
    if (!inventory.value || inventory.value->extents.empty() || !gravity.value ||
        gravity.value->fields != inventory.value) {
        return {{graph::CalculationAction::reject, {}, "Planet gravity does not belong to this inventory"}};
    }
    return {};
}

using PlanetGraph = graph::Graph<graph::Source<Interval>, graph::Source<Inventory>, graph::Source<Gravity>,
                                 graph::Node<"retainInventory", "planet", retainInventory>>;
} // namespace derivean::engine::planetRun::binding
