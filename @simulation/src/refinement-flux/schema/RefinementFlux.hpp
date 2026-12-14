#pragma once
#include "interval/schema/Interval.hpp"
#include "refinement-flux/schema/ComponentFluxDensity.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>
#include <vector>

namespace derivean::simulation::transfer {
struct RefinementFlux {
    std::uint32_t firstPoint;
    std::uint32_t secondPoint;
    interval::Interval firstInterval;
    interval::Interval secondInterval;
    // Signed first-to-second densities, constant on the shared patch and time intersection.
    std::vector<ComponentFluxDensity> components;
    double internalEnergyJoulesPerSquareMeterSecond = 0;
    double kineticEnergyJoulesPerSquareMeterSecond = 0;
    world::Vector3Double momentumKilogramMetersPerSecondPerSquareMeterSecond{};
};
} // namespace derivean::simulation::transfer
