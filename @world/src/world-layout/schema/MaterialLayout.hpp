#pragma once

#include "world-layout/schema/MaterialInsert.hpp"
#include "world-layout/schema/MaterialPatch.hpp"
#include <array>

namespace derivean::world {

// Disjoint metric cubes in owner coordinates. Only fixed owners clip to a root and fill the background.
struct MaterialLayout {
    Vector3Double originMeters;
    std::array<Vector3Double, 3> axes;
    MaterialFill background;
    std::vector<MaterialPatch> patches;
    std::vector<double> supportCubicMeters{};
    std::vector<MaterialInsert> inserts{};
};

} // namespace derivean::world
