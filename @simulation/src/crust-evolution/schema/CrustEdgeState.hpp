#pragma once

#include "crust-evolution/schema/CrustBoundaryRole.hpp"

#include <cstdint>

namespace derivean::simulation::crustEvolution {

// Physical crustal boundary diagnostics on an undirected SCVT edge.
struct CrustEdgeState {
    CrustBoundaryRole boundaryRole = CrustBoundaryRole::Interior;
    // End-state polarity: 0 = no subduction; -1 = firstCellIndex subducts beneath secondCellIndex;
    // +1 = secondCellIndex subducts beneath firstCellIndex.
    std::int8_t subductingSide = 0;
    // Subducting side that produced the step-averaged fluxes below (-1 = first, +1 = second, 0 = none or mixed flip).
    std::int8_t fluxSubductingSide = 0;
    double slabPullForcePerMeterNewtons = 0.0;
    double ridgeCrustProductionMeters = 0.0;
    double subductedBasaltFluxKilogramsPerSecond = 0.0;
    double arcFelsicProductionKilogramsPerSecond = 0.0;
};

} // namespace derivean::simulation::crustEvolution
