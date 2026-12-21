#pragma once

#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/DelaunayBarycentricLocation.hpp"

#include <cstdint>

namespace derivean::world::voronoiSphere {

struct VoronoiSphereGrid;

// O(log N) 20-root 4-ary triangle hierarchy descent + Delaunay walk with strict neighbor tie-break.
[[nodiscard]] DelaunayBarycentricLocation locateDelaunayBarycentric(const VoronoiSphereGrid& grid,
                                                                    const core::Vector3Double& unitDirection) noexcept;

// When computeNearestCell is false, the caller uses only triangle/barycentric weights and nearestCellIndex is
// unspecified (vertex 0 of the matched triangle), skipping the 1-ring Voronoi nearest-vertex ascent.
[[nodiscard]] DelaunayBarycentricLocation locateDelaunayBarycentricWithHint(const VoronoiSphereGrid& grid,
                                                                            const core::Vector3Double& unitDirection,
                                                                            std::uint32_t& hintTriangleIndex,
                                                                            bool computeNearestCell = true) noexcept;

[[nodiscard]] std::uint32_t locateVoronoiCell(const VoronoiSphereGrid& grid,
                                              const core::Vector3Double& unitDirection) noexcept;

} // namespace derivean::world::voronoiSphere
