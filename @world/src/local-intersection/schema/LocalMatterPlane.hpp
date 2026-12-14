#pragma once
#include "material-geometry/schema/BoundaryPlane.hpp"

namespace derivean::world {
struct LocalMatterPlane {
    Vector3Double inward;
    double offsetMeters;
    std::size_t dominantAxis;
    int interiorOrientation;
    bool coordinatePlane;
};
} // namespace derivean::world
