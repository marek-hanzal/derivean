#pragma once

#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>

namespace derivean::simulation::sphere {

// Builds a Spherical Centroidal Voronoi Tessellation (SCVT) sized to targetCellSpacingKilometers,
// applying Lloyd centroidal relaxation (Du, Gunzburger & Ju 2003) and constructing orthogonal
// Voronoi-Delaunay finite-volume edges (Ringler et al. 2010 MPAS) with exact Girard areas.
VoronoiSphereGrid buildVoronoiSphereGrid(
    double targetCellSpacingKilometers,
    double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations = defaultPlanetaryLloydRelaxationIterations
);

// Builds a Spherical Centroidal Voronoi Tessellation at an exact geodesic icosahedral subdivision level
// (e.g. level 1 -> 42 cells, level 4 -> 2,562 cells, level 5 -> 10,242 cells).
VoronoiSphereGrid buildVoronoiSphereGridForSubdivisionLevel(
    std::uint32_t subdivisionLevel,
    double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations = defaultPlanetaryLloydRelaxationIterations
);

// Acquires a cached, immutable shared Spherical Centroidal Voronoi Tessellation for an exact
// geodesic icosahedral subdivision level without copying the underlying topology tables.
[[nodiscard]] std::shared_ptr<const VoronoiSphereGrid> acquireSharedVoronoiSphereGridForSubdivisionLevel(
    std::uint32_t subdivisionLevel,
    double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations = defaultPlanetaryLloydRelaxationIterations
);

} // namespace derivean::simulation::sphere
