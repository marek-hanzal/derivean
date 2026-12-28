#pragma once

#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"

#include <span>

namespace derivean::engine::mesoscaleIncision {

// Applies one conservative symmetric pairwise Roering (1999) nonlinear hillslope and talus transport pass
// using per-node diffusivity and critical slope gradient evaluated from exposed 3D deformed stratigraphy.
void applyMesoscaleHillslopeTransport(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters,
                                      std::span<const double> nodeDiffusivitySquareMetersPerYear,
                                      std::span<const double> nodeCriticalGradient);

} // namespace derivean::engine::mesoscaleIncision
