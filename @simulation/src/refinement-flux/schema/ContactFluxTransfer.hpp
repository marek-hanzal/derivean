#pragma once
#include "material-geometry/schema/ExactPosition.hpp"
#include "refinement-flux/schema/ComponentFluxDensity.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>
#include <vector>

namespace derivean::simulation::transfer::detail {
struct ContactFluxTransfer {
    std::uint32_t firstPoint;
    std::uint32_t secondPoint;
    time::ExactSeconds beginSeconds;
    time::ExactSeconds endSeconds;
    double areaSquareMeters;
    world::ExactPosition positionMeters;
    std::vector<ComponentFluxDensity> components;
    double internalEnergyJoulesPerSquareMeterSecond;
    double kineticEnergyJoulesPerSquareMeterSecond;
    world::Vector3Double momentumKilogramMetersPerSecondPerSquareMeterSecond;
};
} // namespace derivean::simulation::transfer::detail
