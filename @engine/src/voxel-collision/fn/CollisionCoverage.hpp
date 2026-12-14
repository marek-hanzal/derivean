#pragma once
#include "material-geometry/schema/SpaceBox.hpp"

#include <span>

namespace derivean::engine::voxelCollision {

[[nodiscard]] bool coversRay(std::span<const world::SpaceBox> boxes, world::Vector3Double start,
                             world::Vector3Double direction);
[[nodiscard]] bool coversSupportSweep(std::span<const world::SpaceBox> boxes, world::Vector3Double start,
                                      world::Vector3Double end, double radius);

} // namespace derivean::engine::voxelCollision
