#pragma once

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "interior/schema/MantleShell.hpp"

#include <numbers>

namespace derivean::simulation::interior {

// Shell theorem (Bovy, credits.md). Integrate G M(r) / r² through a constant
// density shell. Factoring out the distance preserves even centimetre lifts.
[[nodiscard]] inline double shellPotentialDifference(const MantleShell& shell, double enclosedMassKilograms,
                                                     double lowerRadiusMeters, double upperRadiusMeters) noexcept {
    const double inner = shell.innerRadiusMeters;
    const double coefficient = (4. * std::numbers::pi / 3.) * shell.referenceDensityKilogramsPerCubicMeter;
    const double integral =
        (upperRadiusMeters - lowerRadiusMeters) *
        ((enclosedMassKilograms - coefficient * inner * inner * inner) / (lowerRadiusMeters * upperRadiusMeters) +
         coefficient * (upperRadiusMeters + lowerRadiusMeters) / 2.);
    return gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * integral;
}

} // namespace derivean::simulation::interior
