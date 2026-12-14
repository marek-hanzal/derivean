#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldGradientRange.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::world {
struct MaterialFields {
    std::uint64_t revision;
    std::vector<MaterialVolume> extents;
    std::vector<std::size_t> componentOffsets;
    std::vector<ComponentMass> components;
    std::vector<double> internalEnergyJoules;
    std::vector<Vector3Double> momentumKilogramMetersPerSecond;
    std::vector<MaterialFieldGradientRange> fieldGradientRanges{};
    std::vector<MaterialFieldGradient> fieldGradients{};
};
} // namespace derivean::world
