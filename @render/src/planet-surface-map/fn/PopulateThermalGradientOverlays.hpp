#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::render::world {

// Computes normalized negative surface temperature gradient vectors (-grad_S T, pointing from
// warmer to cooler cells in K/m before normalization) on the orthogonal Voronoi-Delaunay dual
// mesh (Ringler et al. 2010) and highlights median-isotherm and high-gradient Voronoi edges.
void populateThermalGradientOverlays(const simulation::sphere::VoronoiSphereGrid& grid,
                                     std::span<const double> surfaceTemperaturesKelvin, PlanetSurfaceMap& surfaceMap);

} // namespace derivean::render::world
