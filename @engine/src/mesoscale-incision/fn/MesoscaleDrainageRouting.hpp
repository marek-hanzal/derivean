#pragma once

#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleRoutingGraph.hpp"

namespace derivean::engine::mesoscaleIncision {

// Accumulates surface runoff, upstream coarse-grid boundary inflows, and active seepage-face discharges downstream
// along reverse Priority-Flood rank using Freeman (1991) MFD transitioning smoothly into concentrated D8 channels.
void accumulateMesoscaleDischarge(const DifferentialIncisionTile& tile, MesoscaleRoutingGraph& routingGraph);

// Executes deterministic Priority-Flood depression routing (Barnes, Lehman & Mulla 2014), builds the steepest-descent
// D8 receiver graph and CSR topological stack (Braun & Willett 2013), and accumulates discharge [m^3/s].
void buildMesoscaleDrainageAndDischarge(const DifferentialIncisionTile& tile, MesoscaleRoutingGraph& routingGraph);

} // namespace derivean::engine::mesoscaleIncision
