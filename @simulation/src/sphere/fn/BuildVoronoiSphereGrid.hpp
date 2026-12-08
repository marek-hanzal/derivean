#pragma once

#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::sphere {

// Builds a Spherical Centroidal Voronoi Tessellation (SCVT) sized to targetCellSpacingKilometers,
// applying Lloyd centroidal relaxation (Du, Gunzburger & Ju 2003) and constructing orthogonal
// Voronoi-Delaunay finite-volume edges (Ringler et al. 2010 MPAS) with exact Girard areas.
VoronoiSphereGrid buildVoronoiSphereGrid(
    double targetCellSpacingKilometers,
    double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations = 16U
);

} // namespace derivean::simulation::sphere
