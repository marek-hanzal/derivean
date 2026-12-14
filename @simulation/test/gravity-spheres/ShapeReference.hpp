#pragma once
#include "gravity-spheres/SphereGeometry.hpp"
#include "gravity/schema/GravitySample.hpp"

namespace derivean::simulation::test::gravitySpheres {
using Surface = std::span<const Triangle>;

std::vector<Triangle> boundary(std::span<const world::MaterialVolume> volumes, Shape shape);
gravity::GravitySample shapeSample(Surface surface, double densityKilogramsPerCubicMeter,
                                   world::Vector3Double positionMeters, unsigned panels);

struct BoundaryIntegral {
    world::Vector3Double forceNewtons;
    double dilationJoules;
};

BoundaryIntegral integrateBoundary(Surface target, Surface source, double densityKilogramsPerCubicMeter,
                                   unsigned panels);
} // namespace derivean::simulation::test::gravitySpheres
