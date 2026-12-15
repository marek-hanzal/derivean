#pragma once

#include "voronoi-sphere/schema/DelaunayBarycentricLocation.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::world::voronoiSphere {

struct VoronoiSphereGrid;

// O(log N) 20-root 4-ary triangle hierarchy descent + Delaunay walk with strict neighbor tie-break.
[[nodiscard]] DelaunayBarycentricLocation locateDelaunayBarycentric(const VoronoiSphereGrid& grid,
                                                                    const Vector3Double& unitDirection) noexcept;

[[nodiscard]] DelaunayBarycentricLocation locateDelaunayBarycentricWithHint(const VoronoiSphereGrid& grid,
                                                                            const Vector3Double& unitDirection,
                                                                            std::uint32_t& hintTriangleIndex) noexcept;

[[nodiscard]] std::uint32_t locateVoronoiCell(const VoronoiSphereGrid& grid,
                                              const Vector3Double& unitDirection) noexcept;

} // namespace derivean::world::voronoiSphere
