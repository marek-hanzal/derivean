#pragma once
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "surface-height/schema/SurfaceCrossing.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <optional>

namespace derivean::world {
struct SurfaceTraceCrossing {
    SurfaceCrossing crossing;
    MaterialFieldSample occupiedSide;
    // The other side is vacuum. At a selected owner's edge or vertex, a face normal is ambiguous.
    std::optional<Vector3Double> outwardUnitNormal;
};
} // namespace derivean::world
