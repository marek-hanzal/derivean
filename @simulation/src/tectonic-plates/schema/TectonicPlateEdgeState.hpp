#pragma once

#include "tectonic-plates/schema/PlateBoundaryKind.hpp"

namespace derivean::simulation::tectonicPlates {

struct TectonicPlateEdgeState {
    double damage = 0.0;
    double stressPascals = 0.0;
    double yieldStrengthPascals = 0.0;
    PlateBoundaryKind boundaryKind = PlateBoundaryKind::Interior;
    // Positive = convergence (collision / subduction); negative = divergence (rift / ridge).
    double normalConvergenceMetersPerSecond = 0.0;
    double tangentialSlipMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::tectonicPlates
