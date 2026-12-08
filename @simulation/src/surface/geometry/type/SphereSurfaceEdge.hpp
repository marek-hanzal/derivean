#pragma once

#include "surface/geometry/type/SphereSurfaceFaceCoordinate.hpp"

namespace derivean::simulation::surface {

struct SphereSurfaceEdge {
    SphereSurfaceFaceCoordinate firstVertex;
    SphereSurfaceFaceCoordinate secondVertex;

    bool operator==(const SphereSurfaceEdge&) const = default;
};

} // namespace derivean::simulation::surface
