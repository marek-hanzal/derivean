#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "hydrostatic-balance/schema/BalanceDiagnostics.hpp"
#include "hydrostatic-balance/schema/CornerResidual.hpp"
#include <optional>

namespace derivean::simulation::hydrostatic {
struct HydrostaticBalance {
    gravity::GravityMechanics mechanics;
    // Point order. S06 uses face traction. S07 uses mass times the mean S10 pressure acceleration.
    // The pair enters diagnostics in the same basis. Mechanics retains the S05 volume integrals.
    std::vector<world::Vector3Double> pressureForcesNewtons;
    std::vector<world::Vector3Double> gravityForcesNewtons;
    BalanceDiagnostics diagnostics;
    // S07 has a moving mesh. S06 alone supplies no equation of motion at corners.
    std::optional<CornerResidual> corners{};
};
} // namespace derivean::simulation::hydrostatic
