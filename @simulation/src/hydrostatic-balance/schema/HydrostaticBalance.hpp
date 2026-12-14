#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "hydrostatic-balance/schema/BalanceDiagnostics.hpp"

namespace derivean::simulation::hydrostatic {
struct HydrostaticBalance {
    gravity::GravityMechanics mechanics;
    // Inward pressure traction integrated over all four faces, in S01 point order.
    std::vector<world::Vector3Double> pressureForcesNewtons;
    BalanceDiagnostics diagnostics;
};
} // namespace derivean::simulation::hydrostatic
