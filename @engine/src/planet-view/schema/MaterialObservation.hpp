#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <vector>

namespace derivean::engine::planetView {
// The original component ledger guards the S10 slot against replacement by a smaller S09e child.
struct MaterialObservation {
    std::uint64_t runIdentity;
    std::uint64_t revision;
    world::Vector3Double siteMeters;
    std::uint32_t point;
    std::vector<world::ComponentMass> components;
    world::Vector3Double centroidMeters;
    double volumeCubicMeters;
    double temperatureKelvin;
};
} // namespace derivean::engine::planetView
