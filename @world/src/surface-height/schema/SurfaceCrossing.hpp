#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::world {
struct SurfaceCrossing {
    Vector3Double positionMeters;
    double distanceMeters;
    // Index in the retained fields on the occupied side, even if the rounded position reads as vacuum.
    std::uint32_t point;
    bool entering;
    bool operator==(const SurfaceCrossing&) const = default;
};
} // namespace derivean::world
