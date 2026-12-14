#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-sphere/schema/SphereIntersection.hpp"

namespace derivean::world {
[[nodiscard]] SphereIntersection classifyTetrahedronInSphere(const MaterialVolume& volume, Vector3Double centerMeters,
                                                             double radiusMeters);
} // namespace derivean::world
