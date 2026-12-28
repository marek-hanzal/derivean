#pragma once

#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"
#include "mesoscale-incision/schema/MesoscaleRoutingGraph.hpp"

namespace derivean::engine::mesoscaleIncision {

// Executes one conservative coupled mesoscale evolution step:
// 1) Horizon-contact-splitting implicit stream-power incision + glacial abrasion + seepage sapping (Braun & Willett
// 2013), 2) Reverse-stack alluvial deposition and exact boundary sediment export accounting (Yuan et al. 2019), 3)
// Symmetric pairwise Roering (1999) nonlinear hillslope and talus transport with exact volume conservation.
void executeMesoscaleStratifiedEvolutionStep(DifferentialIncisionTile& tile,
                                             const MesoscaleIncisionParameters& parameters,
                                             const MesoscaleRoutingGraph& routingGraph);

} // namespace derivean::engine::mesoscaleIncision
