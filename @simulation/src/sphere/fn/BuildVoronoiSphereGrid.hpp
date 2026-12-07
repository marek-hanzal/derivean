#pragma once

#include "math/type/Vector3Double.hpp"
#include "sphere/type/DelaunayBarycentricLocation.hpp"
#include "sphere/type/GeographicCoordinatesDegrees.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::simulation::sphere {

// Builds a Spherical Centroidal Voronoi Tessellation (SCVT) sized to targetCellSpacingKilometers,
// applying Lloyd centroidal relaxation (Du, Gunzburger & Ju 2003) and constructing orthogonal
// Voronoi-Delaunay finite-volume edges (Ringler et al. 2010 MPAS) with exact Girard areas.
VoronoiSphereGrid buildVoronoiSphereGrid(
    double targetCellSpacingKilometers,
    double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations = 16U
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

// Canonical ECEF <-> geographic conversion (East-positive longitude, matching local ENU east = cross(+Y, up)):
// +Y is North Pole (+90 deg lat), +X is Prime Meridian (0 deg lon), -Z is +90 deg East, +Z is -90 deg (90 deg West),
// and -X is +/-180 deg (antimeridian).
GeographicCoordinatesDegrees computeGeographicCoordinatesDegrees(
    const math::Vector3Double& unitDirection
) noexcept;

math::Vector3Double computeDirectionFromGeographicDegrees(
    double latitudeDegrees,
    double longitudeDegrees
) noexcept;

// Geographic tangents at the query direction, with a fixed basis only at the poles.
void computeGeographicEastNorthTangents(
    const math::Vector3Double& unitNormal,
    math::Vector3Double& eastTangent,
    math::Vector3Double& northTangent
) noexcept;

} // namespace derivean::simulation::sphere
