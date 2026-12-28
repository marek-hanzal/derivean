#pragma once

#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"

namespace derivean::engine::mesoscaleIncision {

// Builds the per-node near-surface PorousPermeabilityField by scanning each node's 3D deformed stratigraphic profile
// downward from surfaceElevationMeters until the shallowest low-permeability sealing horizon.
// Parallelized deterministically across tile rows when parameters.workQueue != nullptr (bit-exact 1T == NT).
void buildPorousPermeabilityField(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters);

} // namespace derivean::engine::mesoscaleIncision
