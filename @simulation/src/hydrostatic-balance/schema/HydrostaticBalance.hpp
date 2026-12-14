#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "hydrostatic-balance/schema/BalanceDiagnostics.hpp"

namespace derivean::simulation::hydrostatic {
struct HydrostaticBalance {
    gravity::GravityMechanics mechanics;
    // Point order. S06 uses face traction. S07 uses mass times the mean S10 pressure acceleration.
    // Its residual uses the matching projected gravity, while mechanics retains the raw integrals.
    std::vector<world::Vector3Double> pressureForcesNewtons;
    BalanceDiagnostics diagnostics;
};
} // namespace derivean::simulation::hydrostatic
