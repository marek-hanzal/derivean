#pragma once
#include "matter/schema/ComponentMass.hpp"
#include <span>

namespace derivean::simulation::hydrostatic {
// Extensive quantities for one shell, excluding all inner shells.
struct GeometryLayer {
    std::span<const world::ComponentMass> components;
    double volumeCubicMeters;
    double internalEnergyJoules;
};
} // namespace derivean::simulation::hydrostatic
