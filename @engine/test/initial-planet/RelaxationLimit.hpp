#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "initial-planet/schema/Initialization.hpp"

namespace derivean::engine::test {
// Use the prescribed stopping rule, independent of the reported residual and the S06 grid budget.
inline double relaxationLimit(double tolerance, double massKilograms, double radiusMeters) {
    require(tolerance > 0 && tolerance <= 1.e-12 && massKilograms > 0 && radiusMeters > 0,
            "Unresolved S07 acceleration scale or relaxed radial tolerance");
    return std::sqrt(tolerance) *
           simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms /
           (radiusMeters * radiusMeters);
}

inline double checkRelaxation(const initialPlanet::Initialization& initial,
                              const simulation::hydrostatic::RadialInput& input) {
    const auto& planet = initial.planet;
    const auto target =
        relaxationLimit(input.relativeTolerance, initial.parameters.massKilograms, planet.radial.radiusMeters);
    require(planet.balance.corners && initial.relaxationIterations > 0 && initial.relaxationIterations <= 128,
            std::format("S07 missing corner diagnostics or {} relaxation updates outside [1,128]",
                        initial.relaxationIterations));
    compare(planet.balance.corners->maximumAccelerationMetersPerSecondSquared, 0, "S07 relaxed peak m/s^2", target);
    return target;
}
} // namespace derivean::engine::test
