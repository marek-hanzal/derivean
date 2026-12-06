#pragma once

#include "math/type/Vector3Double.hpp"
#include "sphere/type/DelaunayBarycentricLocation.hpp"
#include "sphere/type/GeographicCoordinatesDegrees.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::simulation::sphere {

// Builds a Spherical Centroidal Voronoi Tessellation (SCVT) by recursively subdividing a regular
// icosahedron, applying Lloyd centroidal relaxation (Du, Gunzburger & Ju 2003), and constructing
// orthogonal Voronoi-Delaunay finite-volume edges (Ringler et al. 2010 MPAS) with exact Girard areas.
VoronoiSphereGrid buildVoronoiSphereGrid(
    std::uint32_t subdivisionLevel,
    double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations = 12U
);

DelaunayBarycentricLocation locateDelaunayBarycentric(
    const VoronoiSphereGrid& grid,
    const math::Vector3Double& unitDirection
) noexcept;

// Coherent O(1) Delaunay adjacency walk seeded from the previous triangle index (updates hintTriangleIndex in place).
DelaunayBarycentricLocation locateDelaunayBarycentricWithHint(
    const VoronoiSphereGrid& grid,
    const math::Vector3Double& unitDirection,
    std::uint32_t& hintTriangleIndex
) noexcept;

std::uint32_t locateVoronoiCell(
    const VoronoiSphereGrid& grid,
    const math::Vector3Double& unitDirection
) noexcept;

GeographicCoordinatesDegrees computeGeographicCoordinatesDegrees(
    const math::Vector3Double& unitDirection
) noexcept;

math::Vector3Double computeDirectionFromGeographicDegrees(
    double latitudeDegrees,
    double longitudeDegrees
) noexcept;

} // namespace derivean::simulation::sphere
