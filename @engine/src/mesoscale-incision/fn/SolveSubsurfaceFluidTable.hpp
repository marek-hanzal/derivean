#pragma once

#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"

namespace derivean::engine::mesoscaleIncision {

// Solves the quasi-steady unconfined perched/phreatic subsurface fluid table over the shallowest low-permeability
// sealing horizon using parallel Red-Black Projected SOR with Picard transmissivity updates (bit-exact 1T == NT).
// Outputs SeepageFaceDischarge wherever incised topography intersects a saturated permeable horizon and populates
// the exact finite-volume fluid mass-balance ledger (recharge == seepage + boundary outflow).
void solveSubsurfaceFluidTable(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters);

} // namespace derivean::engine::mesoscaleIncision
