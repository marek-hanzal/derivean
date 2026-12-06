#pragma once

#include "math/type/Vector3Double.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

namespace derivean::engine::voxel {

SurfaceAnchor buildSurfaceAnchorAtDirection(
    const simulation::sphere::VoronoiSphereGrid& grid,
    const simulation::math::Vector3Double& unitDirection
) noexcept;

// Converts a local tangent offset (east, north) in meters from SurfaceAnchor
// to the exact unit direction on the spherical planet.
simulation::math::Vector3Double convertLocalOffsetToPlanetDirection(
    const SurfaceAnchor& surfaceAnchor,
    double offsetEastMeters,
    double offsetNorthMeters
) noexcept;

// Parallel-transports SurfaceAnchor smoothly across the planet surface when walking or flying.
SurfaceAnchor advanceSurfaceAnchorByLocalMeters(
    const simulation::sphere::VoronoiSphereGrid& grid,
    const SurfaceAnchor& currentAnchor,
    double deltaEastMeters,
    double deltaNorthMeters
) noexcept;

double computeSphericalCurvatureDropMeters(
    double offsetEastMeters,
    double offsetNorthMeters,
    double planetRadiusMeters
) noexcept;

} // namespace derivean::engine::voxel
