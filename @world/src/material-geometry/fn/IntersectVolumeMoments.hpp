#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "material-geometry/schema/VolumeIntersection.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <optional>

namespace derivean::world {
// Closed intersection of a nondegenerate tetrahedron and a box (zero-width axes are allowed).
// Empty support has no vertices. A face, edge or point touch has vertices and zero moments.
// Returns no value for invalid input or an unrepresentable result. Use an origin close to the support.
[[nodiscard]] std::optional<VolumeIntersection> intersectVolumeMoments(const MaterialVolume& volume, SpaceBox box,
                                                                       Vector3Double originMeters);
} // namespace derivean::world
