#pragma once

#include "geometry/type/Vec3.hpp"

namespace derivean::tectonics {

// Typed domain event for a great megathrust earthquake rupture along a convergent plate boundary
// (Hanks & Kanamori 1979; Heuret et al. 2011; Wells & Coppersmith 1994).
struct MegathrustRupture {
    double ageYears{};
    geometry::Vec3 unitDir{};
    double energyJoules{};
    double rupturedMassKg{};
    double momentMagnitude{};
};

} // namespace derivean::tectonics
