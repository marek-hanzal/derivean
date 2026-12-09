#pragma once

#include <cstddef>

namespace derivean::simulation::postImpact {

// First geodesic subdivision of the base icosahedron: 12 vertices + 30 edge midpoints.
inline constexpr std::size_t postImpactPlanetRegionCount = 42U;
// Euler characteristic of the dual spherical triangulation. Each edge has two faces.
inline constexpr std::size_t postImpactPlanetEdgeCount = 3U * postImpactPlanetRegionCount - 6U;

} // namespace derivean::simulation::postImpact
