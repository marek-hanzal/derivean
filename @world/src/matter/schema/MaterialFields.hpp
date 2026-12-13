#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter/schema/ComponentMass.hpp"
#include <vector>

namespace derivean::world {
struct MaterialFields {
    std::uint64_t revision;
    std::vector<MaterialVolume> extents;
    std::vector<std::size_t> componentOffsets;
    std::vector<ComponentMass> components;
    std::vector<double> internalEnergyJoules;
    std::vector<Vector3Double> momentumKilogramMetersPerSecond;
};
} // namespace derivean::world
