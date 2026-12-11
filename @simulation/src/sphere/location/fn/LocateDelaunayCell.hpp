#pragma once

#include "math/schema/Vector3Double.hpp"
#include "sphere/schema/DelaunayBarycentricLocation.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

namespace derivean::simulation::sphere {

DelaunayBarycentricLocation locateDelaunayBarycentric(const VoronoiSphereGrid& grid,
                                                      const math::Vector3Double& unitDirection) noexcept;

// Coherent O(1) Delaunay adjacency walk seeded from the previous triangle index (updates hintTriangleIndex in place).
DelaunayBarycentricLocation locateDelaunayBarycentricWithHint(const VoronoiSphereGrid& grid,
                                                              const math::Vector3Double& unitDirection,
                                                              std::uint32_t& hintTriangleIndex) noexcept;

std::uint32_t locateVoronoiCell(const VoronoiSphereGrid& grid, const math::Vector3Double& unitDirection) noexcept;

} // namespace derivean::simulation::sphere
