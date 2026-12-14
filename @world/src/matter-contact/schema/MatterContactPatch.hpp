#pragma once
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::world {
struct MatterContactPatch {
    // No opposite owner means known vacuum on the normal side.
    std::optional<std::uint32_t> oppositePoint;
    std::vector<Vector3Double> polygonMeters;
    Vector3Double positionMeters;
    Vector3Double outwardUnitNormal;
    double areaSquareMeters;
    // Both traces are evaluated at the same exact area centroid, before the position is rounded.
    MaterialFieldSample ownerState;
    std::optional<MaterialFieldSample> oppositeState;
};
} // namespace derivean::world
