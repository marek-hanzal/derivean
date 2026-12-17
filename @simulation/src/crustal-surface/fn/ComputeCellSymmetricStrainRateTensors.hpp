#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Area-weighted 2D symmetric tangent strain-rate tensor components in each Voronoi cell's local (east, north) basis.
struct CellSymmetricStrainRateTensor {
    double epsilonEastEastPerSecond = 0.0;
    double epsilonNorthNorthPerSecond = 0.0;
    double epsilonEastNorthPerSecond = 0.0;
};

// Computes each Voronoi cell's area-weighted symmetric tangent strain-rate tensor from incident flat-chord Delaunay
// triangles transported via exact orthogonal polar-decomposition local-frame rotations. Strictly frame-invariant:
// adding any 3D rigid solid-body rotation (Omega x r) leaves every tensor component invariant to machine precision,
// and execution is bitwise identical across single-threaded and WorkQueue schedules.
void computeCellSymmetricStrainRateTensors(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                           double planetRadiusMeters,
                                           std::span<const double> velocityEastMetersPerSecond,
                                           std::span<const double> velocityNorthMetersPerSecond,
                                           std::vector<CellSymmetricStrainRateTensor>& tensorsOut,
                                           core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
