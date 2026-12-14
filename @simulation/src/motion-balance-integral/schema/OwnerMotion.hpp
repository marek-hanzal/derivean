#pragma once
#include "matter/schema/EndpointSum.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion::detail {
// Keep the bulk and variation terms separate even if their sum rounds to the bulk term.
struct OwnerMotion {
    double massKilograms = 0;
    world::EndpointSum bulkKineticEnergy;
    double relativeKineticEnergyJoules = 0;
    world::Vector3Double angularMomentumAboutCentroidKilogramSquareMetersPerSecond{};
    world::Vector3Double massMomentAboutCentroidKilogramMeters{};
    double maximumMomentumVariationKilogramMetersPerSecond = 0;
};
} // namespace derivean::simulation::motion::detail
