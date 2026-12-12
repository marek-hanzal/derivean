#pragma once

#include "world-layout/schema/MaterialPatch.hpp"
#include <array>

namespace derivean::world {

// Sparse disjoint metric cubes clipped to this root. The remaining space has one fill.
struct MaterialLayout {
    Vector3Double originMeters;
    std::array<Vector3Double, 3> axes;
    MaterialFill background;
    std::vector<MaterialPatch> patches;
    std::vector<double> supportCubicMeters{};
};

} // namespace derivean::world
