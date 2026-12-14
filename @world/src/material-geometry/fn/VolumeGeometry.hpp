#pragma once
#include "material-geometry/schema/BoundaryPlane.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::world {
[[nodiscard]] bool finitePosition(Vector3Double position);
[[nodiscard]] bool validBox(SpaceBox box);
[[nodiscard]] double boxVolume(SpaceBox box);
[[nodiscard]] SpaceBox volumeBounds(const MaterialVolume& volume);
[[nodiscard]] Vector3Double volumeCentroid(const MaterialVolume& volume);
[[nodiscard]] double materialVolumeCubicMeters(const MaterialVolume& volume);
[[nodiscard]] Vector3Double orientedAreaVector(Vector3Double first, Vector3Double second);
[[nodiscard]] std::array<BoundaryPlane, 4> volumePlanes(const MaterialVolume& volume);
[[nodiscard]] bool containsPosition(const MaterialVolume& volume, Vector3Double position);
[[nodiscard]] bool interiorsIntersect(const MaterialVolume& first, const MaterialVolume& second);
// The edge-axis part of the box and tetrahedron separation test. Check coordinate and face axes separately.
[[nodiscard]] bool separatedByBoxEdge(const MaterialVolume& volume, SpaceBox box);
[[nodiscard]] double intersectVolume(const MaterialVolume& volume, SpaceBox box);

[[nodiscard]] inline double planeEvaluation(const BoundaryPlane& plane, Vector3Double position) {
    return computeDotProduct(plane.inward, subtractVectors(position, plane.cornersMeters.front()));
}
} // namespace derivean::world
