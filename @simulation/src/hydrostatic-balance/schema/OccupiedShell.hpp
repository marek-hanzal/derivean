#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>

namespace derivean::simulation::hydrostatic::balance {
// Geometric and extensive measurements from the tetrahedra, in center-out order.
struct OccupiedShell {
    std::size_t firstPoint;
    std::size_t pointsPerFace;
    double innerRadiusMeters;
    double halfVolumeRadiusMeters;
    double outerRadiusMeters;
    double enclosedMassKilograms;
    world::Vector3Double closestSurfaceMeters;
    world::Vector3Double farthestSurfaceMeters;
};
} // namespace derivean::simulation::hydrostatic::balance
