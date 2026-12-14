#pragma once
#include "local-intersection/schema/LocalMatterPlane.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include <span>

namespace derivean::world {
[[nodiscard]] double clipConvexVolume(SpaceBox box, std::span<const LocalMatterPlane> planes);

[[nodiscard]] double evaluateLocalPlane(const LocalMatterPlane& plane, Vector3Double point);
} // namespace derivean::world
