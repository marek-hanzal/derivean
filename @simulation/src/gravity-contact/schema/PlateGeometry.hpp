#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::gravity {
struct PlateGeometry {
    world::Vector3Double faceNormal;
    world::Vector3Double sliceDirection;
    double thicknessMeters;
};
} // namespace derivean::simulation::gravity
