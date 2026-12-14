#pragma once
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
};
} // namespace derivean::world
