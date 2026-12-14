#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion::detail {
// Keep the bulk and variation terms separate even if their sum rounds to the bulk term.
struct OwnerMotion {
    double massKilograms = 0;
    double bulkKineticEnergyJoules = 0;
    double relativeKineticEnergyJoules = 0;
    world::Vector3Double angularMomentumAboutCentroidKilogramSquareMetersPerSecond{};
    world::Vector3Double massMomentAboutCentroidKilogramMeters{};
    double maximumMomentumVariationKilogramMetersPerSecond = 0;
};
} // namespace derivean::simulation::motion::detail
