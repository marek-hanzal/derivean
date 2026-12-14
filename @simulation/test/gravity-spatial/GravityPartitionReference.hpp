#pragma once

#include "gravity-spheres/ShapeReference.hpp"

namespace derivean::simulation::test::gravitySpatial {
using TetrahedronSurface = std::array<gravitySpheres::Triangle, 4>;

struct BoundaryWrench {
    world::Vector3Double forceNewtons;
    world::Vector3Double torqueNewtonMeters;
    double dilationJoules;
};

TetrahedronSurface tetrahedronSurface(const world::MaterialVolume& volume);
BoundaryWrench boundaryWrench(gravitySpheres::Surface target, gravitySpheres::Surface source,
                              world::Vector3Double torqueOriginMeters, unsigned panels);
} // namespace derivean::simulation::test::gravitySpatial
